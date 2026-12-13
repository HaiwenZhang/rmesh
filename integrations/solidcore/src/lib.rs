//! SolidCore STEP adapter. All geometry and surface discretization stay upstream.
use rmesh_cdt::volume::Surface;
use solidcore_step::{p21, topology, units};
use solidcore_tess::{MeshSpec, PlanarFaces};
use std::{collections::BTreeSet, fmt::Write};

pub type Result<T> = std::result::Result<T, String>;
pub struct Part {
    pub solid: topology::Solid,
    pub mm_per_unit: f64,
    pub volume_mm3: Option<f64>,
    pub bounds: ([f64; 3], [f64; 3]),
}
pub struct Inspection {
    pub parts: Vec<Part>,
    pub errors: Vec<String>,
    pub instances: usize,
}
impl Inspection {
    pub fn single(&self) -> Result<&Part> {
        if !self.errors.is_empty() {
            return Err(self.errors.join(" | "));
        }
        match self.parts.as_slice() {
            [part] if self.instances == 0 => Ok(part),
            _ => Err("expected one standalone solid, no assembly instances".into()),
        }
    }
}
// Guard against a missing length context before the upstream mm default is used.
fn unit(ex: &p21::Exchange, item: u64) -> Result<f64> {
    let mut factors = Vec::new();
    for entity in ex.entities.values() {
        for r in &entity.records {
            if !r.name.ends_with("REPRESENTATION") {
                continue;
            }
            let Some(items) = r.params.get(1).and_then(p21::Param::as_list) else {
                continue;
            };
            if !items.iter().any(|v| v.as_ref_id() == Some(item)) {
                continue;
            }
            let ctx = r
                .params
                .get(2)
                .and_then(p21::Param::as_ref_id)
                .ok_or("missing representation context")?;
            let u = r
                .params
                .get(2)
                .and_then(p21::Param::as_ref_id)
                .and_then(|id| ex.get(id))
                .and_then(|c| c.record("GLOBAL_UNIT_ASSIGNED_CONTEXT"))
                .and_then(|v| v.first())
                .and_then(p21::Param::as_list)
                .ok_or_else(|| format!("item #{item}: no unit context"))?;
            let lengths: Vec<_> = u
                .iter()
                .filter_map(p21::Param::as_ref_id)
                .filter_map(|id| units::length_mm(ex, id))
                .collect();
            match lengths.as_slice() {
                [x] if x.is_finite() && *x > 0. && units::context(ex, ctx).units.len == *x => {
                    factors.push(*x)
                }
                _ => return Err(format!("item #{item}: unknown or ambiguous length unit")),
            }
        }
    }
    let factor = *factors
        .first()
        .ok_or_else(|| format!("item #{item}: missing direct representation or length unit"))?;
    if factors.iter().any(|&v| v != factor) {
        return Err("conflicting length units".into());
    }
    Ok(factor)
}
pub fn inspect(text: &str) -> Result<Inspection> {
    let ex = p21::parse(text).map_err(|e| format!("STEP syntax: {e:?}"))?;
    if !ex.duplicates.is_empty() {
        return Err(format!("duplicate STEP IDs: {:?}", ex.duplicates));
    }
    let instances = ex
        .entities
        .values()
        .filter(|e| {
            e.records.iter().any(|r| {
                matches!(
                    r.name.as_str(),
                    "MAPPED_ITEM"
                        | "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                        | "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
                )
            })
        })
        .count();
    let input = topology::read_solids(&ex);
    let mut errors: Vec<_> = input
        .failures
        .iter()
        .map(|e| format!("item #{}: {}", e.item, e.message))
        .collect();
    let mut parts = Vec::new();
    for solid in input.solids {
        let id = solid.item;
        let load = || -> Result<Part> {
            let mm_per_unit = unit(&ex, id)?;
            let (body, _) = solidcore_ops::Body::from_record(&solid.brep, false)
                .map_err(|e| format!("B-rep validation: {e:?}"))?;
            let bounds = body.bounds().map_err(|e| format!("bounds: {e:?}"))?;
            let volume_mm3 = body.mass_properties(1e-6).ok().map(|m| m.volume);
            Ok(Part {
                volume_mm3,
                solid,
                mm_per_unit,
                bounds,
            })
        };
        match load() {
            Ok(p) => parts.push(p),
            Err(e) => errors.push(format!("item #{id}: {e}")),
        }
    }
    if parts.is_empty() && errors.is_empty() {
        errors.push("no supported STEP solid".into())
    }
    Ok(Inspection {
        parts,
        errors,
        instances,
    })
}
pub struct Skin {
    pub points: Vec<[f64; 3]>,
    pub triangles: Vec<([usize; 3], u32)>,
    pub unshaped: usize,
}
impl Skin {
    pub fn surface(&self) -> Result<Surface> {
        Surface::new(self.points.clone(), self.triangles.iter().copied()).map_err(str::to_owned)
    }
    pub fn obj(&self) -> String {
        let mut out = String::from("# rmesh-cad millimetres; g = STEP face id\n");
        for [x, y, z] in &self.points {
            let _ = writeln!(out, "v {x} {y} {z}");
        }
        let mut prev = 0;
        for &(t, tag) in &self.triangles {
            if tag != prev {
                let _ = writeln!(out, "g {tag}");
                prev = tag;
            }
            let [a, b, c] = t.map(|i| i + 1);
            let _ = writeln!(out, "f {a} {b} {c}");
        }
        out
    }
}
pub fn tessellate(part: &Part, chord: f64, size: Option<f64>) -> Result<Skin> {
    tessellate_sized(part, chord, size, None)
}
pub fn tessellate_sized(
    part: &Part,
    chord: f64,
    size: Option<f64>,
    sizing: Option<&geometry::Sizing>,
) -> Result<Skin> {
    let b = &part.solid.brep;
    let extent = rmesh_geometry::distance2(part.bounds.0, part.bounds.1).sqrt();
    let mut spec = MeshSpec::chord(chord);
    spec.size = size;
    let mode = if size.is_some() {
        PlanarFaces::Shaped
    } else {
        PlanarFaces::Compact
    };
    let callback = sizing.map(|field| move |v: solidcore_record::Vec3| field.at(v.into()));
    let (plan, stats) = solidcore_tess::mesh_with_planar(
        b,
        &spec,
        mode,
        extent,
        callback
            .as_ref()
            .map(|f| f as &(dyn Fn(solidcore_record::Vec3) -> f64 + Sync)),
    )
    .map_err(|e| format!("meshing: {e}"))?;
    if !stats.unmeshed.is_empty()
        || !stats.lenient.is_empty()
        || !stats.unsampled_edges.is_empty()
        || !stats.edges_capped.is_empty()
        || !stats.over_tolerance.is_empty()
    {
        return Err(format!("incomplete or over-tolerance surface: {stats:?}"));
    }
    let (w, refused) = plan.welded().map_err(|e| format!("weld: {e}"))?;
    if !refused.is_empty()
        || w.tri_face.len() != w.triangles.len()
        || b.faces.len() != part.solid.face_origin.len()
    {
        return Err(format!(
            "invalid face mapping or rejected faces: {refused:?}"
        ));
    }
    let mut seen = BTreeSet::new();
    let mut triangles = Vec::new();
    let mut directed = BTreeSet::new();
    for (tri, i) in w.triangles.into_iter().zip(w.tri_face) {
        let id = *part
            .solid
            .face_origin
            .get(i as usize)
            .ok_or("unknown face index")?;
        if !(1..=i32::MAX as u64).contains(&id) {
            return Err(format!(
                "face #{id} cannot be represented by an MSH 2.2 physical tag"
            ));
        }
        for j in 0..3 {
            if !directed.insert((tri[j], tri[(j + 1) % 3])) {
                return Err(format!("face #{id}: repeated directed edge on surface"));
            }
        }
        seen.insert(i);
        triangles.push((tri.map(|v| v as usize), id as u32));
    }
    if directed.iter().any(|&(a, b)| !directed.contains(&(b, a))) {
        return Err("open or inconsistently oriented surface".into());
    }
    if seen.len() != b.faces.len() {
        return Err("missing CAD face in tessellation".into());
    }
    Ok(Skin {
        points: w.positions.into_iter().map(Into::into).collect(),
        triangles,
        unshaped: stats.unshaped.len(),
    })
}
pub fn sample(kind: &str) -> Result<String> {
    use solidcore_step::write::product::{Header, solidcore_bodies};
    if kind == "assembly" {
        return assembly::example();
    }
    let body = match kind {
        "block" => solidcore_ops::make_box([0.; 3], [10., 20., 30.]),
        "cylinder" => solidcore_ops::make_cylinder([0.; 3], 5., 20.),
        _ => return Err("expected block or cylinder".into()),
    }
    .map_err(|e| format!("primitive: {e:?}"))?;
    solidcore_bodies(&[(kind, &body)], &Header::default())
        .map_err(|e| format!("STEP writer: {e:?}"))
}
pub mod assembly;
pub mod geometry;
