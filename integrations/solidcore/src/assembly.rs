//! Rigid STEP instance graph. SolidCore parses and evaluates placements;
//! repeated part definitions are traversed once per occurrence.
use super::{Result, inspect, tessellate};
use rmesh_io::model::Model;
use solidcore_step::{
    geom::{Placement, Transform},
    material,
    p21::{self, Param},
    read::Reader,
    units,
    write::product::*,
};
use std::collections::{BTreeMap, BTreeSet};
type P = [f64; 3];
#[derive(Clone, Copy)]
struct Move {
    from: Placement,
    to: Transform,
}
impl Move {
    fn apply(self, p: P) -> P {
        let d = rmesh_geometry::sub(p, self.from.origin);
        let dot = |v: P| v.iter().zip(d).map(|(x, y)| x * y).sum();
        self.to.point([
            dot(self.from.ref_direction),
            dot(self.from.y()),
            dot(self.from.axis),
        ])
    }
}
pub fn example() -> Result<String> {
    let solid = solidcore_ops::make_box([0.; 3], [1.; 3]).map_err(|e| format!("{e:?}"))?;
    let (b, _) = solid.to_record().map_err(|e| format!("{e:?}"))?;
    let child = |n: &str| ExportProduct {
        name: n.to_owned(),
        bodies: vec![ExportBody {
            name: n.into(),
            record: &b,
            color: None,
            faces: vec![],
            layer: String::new(),
            material: Some(Material {
                name: n.into(),
                density: 1.,
            }),
        }],
        children: vec![],
    };
    let pos = |x| {
        [
            [1., 0., 0., 0.],
            [0., 1., 0., 0.],
            [0., 0., 1., 0.],
            [x, 0., 0., 1.],
        ]
    };
    let root = ExportProduct {
        name: "pair".into(),
        bodies: vec![],
        children: vec![(1, pos(0.), "left".into()), (2, pos(1.), "right".into())],
    };
    products(
        &[root, child("steel"), child("copper")],
        0,
        &Header::default(),
    )
    .map_err(|e| format!("{e:?}"))
}
fn reference(v: &[Param], i: usize) -> Result<u64> {
    v.get(i)
        .and_then(Param::as_ref_id)
        .ok_or_else(|| "missing STEP reference".into())
}
fn boundary(tris: &[[usize; 3]]) -> BTreeSet<[usize; 2]> {
    let mut e = BTreeSet::new();
    for t in tris {
        for j in 0..3 {
            let mut k = [t[j], t[(j + 1) % 3]];
            k.sort_unstable();
            if !e.insert(k) {
                e.remove(&k);
            }
        }
    }
    e
}
pub fn mesh(text: &str, chord: f64, size: Option<f64>, budget: usize) -> Result<Model> {
    let input = inspect(text)?;
    if !input.errors.is_empty() {
        return Err(input.errors.join(" | "));
    }
    let ex = p21::parse(text).map_err(|e| format!("{e:?}"))?;
    let entity = |k| ex.get(k).ok_or_else(|| format!("missing STEP entity #{k}"));
    let mut children = BTreeMap::<u64, Vec<(u64, Move)>>::new();
    let mut nested = BTreeSet::new();
    let mut items = BTreeMap::<u64, Vec<u64>>::new();
    let mut linked = BTreeMap::<u64, Vec<u64>>::new();
    let mut defs = BTreeMap::new();
    let reader = |rep: u64| -> Result<Reader<'_>> {
        let context = reference(entity(rep)?.params(), 2)?;
        let ctx = units::context(&ex, context);
        let declared = entity(context)?
            .record("GLOBAL_UNIT_ASSIGNED_CONTEXT")
            .and_then(|p| p.first())
            .and_then(Param::as_list)
            .ok_or("missing placement units")?;
        if !declared
            .iter()
            .filter_map(Param::as_ref_id)
            .any(|i| units::length_mm(&ex, i) == Some(ctx.units.len))
        {
            return Err("unknown placement units".into());
        }
        Ok(Reader::new(&ex, ctx.units))
    };
    let placement = |parent: u64, child: u64, source: u64, target: u64| -> Result<Move> {
        let from = reader(child)?
            .placement(source)
            .map_err(|e| format!("{e:?}"))?;
        let r = reader(parent)?;
        let to = if entity(target)?.has("CARTESIAN_TRANSFORMATION_OPERATOR_3D") {
            r.transform(target).map_err(|e| format!("{e:?}"))?
        } else {
            let a = r.placement(target).map_err(|e| format!("{e:?}"))?;
            Transform {
                origin: a.origin,
                x: a.ref_direction,
                y: a.y(),
                z: a.axis,
                scale: 1.,
            }
        };
        if !to.is_proper() || to.scale != 1. {
            return Err("only rigid, orientation-preserving STEP transforms are supported".into());
        }
        Ok(Move { from, to })
    };
    let mut uses = 0;
    let mut relation_count = 0;
    let mut mapped = BTreeSet::new();
    for (&id, e) in &ex.entities {
        if e.has("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
            uses += 1
        }
        if e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") {
            let relation = e
                .record("REPRESENTATION_RELATIONSHIP")
                .ok_or("unsupported placement relationship")?;
            let child = reference(relation, 2)?;
            let parent = reference(relation, 3)?;
            let tr = entity(reference(
                e.record("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
                    .ok_or("missing transform")?,
                0,
            )?)?;
            if tr.name() != "ITEM_DEFINED_TRANSFORMATION" {
                return Err("only rigid item placements supported".into());
            }
            relation_count += 1;
            let tr = placement(
                parent,
                child,
                reference(tr.params(), 2)?,
                reference(tr.params(), 3)?,
            )?;
            children.entry(parent).or_default().push((child, tr));
            nested.insert(child);
        } else if e.name() == "SHAPE_REPRESENTATION_RELATIONSHIP" {
            linked
                .entry(reference(e.params(), 2)?)
                .or_default()
                .push(reference(e.params(), 3)?)
        } else if e.name() == "SHAPE_DEFINITION_REPRESENTATION" {
            let shape = entity(reference(e.params(), 0)?)?;
            if let Some(def) = shape.record("PRODUCT_DEFINITION_SHAPE") {
                defs.insert(reference(e.params(), 1)?, reference(def, 2)?);
            }
        } else if e.name().ends_with("SHAPE_REPRESENTATION")
            && let Some(list) = e.params().get(1).and_then(Param::as_list)
        {
            for item in list.iter().filter_map(Param::as_ref_id) {
                let record = entity(item)?;
                if record.has("MAPPED_ITEM") {
                    let map = entity(reference(record.params(), 1)?)?;
                    if !map.has("REPRESENTATION_MAP") {
                        return Err("invalid mapped item source".into());
                    }
                    let child = reference(map.params(), 1)?;
                    let tr = placement(
                        id,
                        child,
                        reference(map.params(), 0)?,
                        reference(record.params(), 2)?,
                    )?;
                    children.entry(id).or_default().push((child, tr));
                    nested.insert(child);
                    mapped.insert(item);
                }
                if input.parts.iter().any(|p| p.solid.item == item) {
                    items.entry(id).or_default().push(item)
                }
            }
        }
    }
    if ex
        .entities
        .iter()
        .any(|(id, e)| e.has("MAPPED_ITEM") && !mapped.contains(id))
    {
        return Err("unreferenced mapped instance".into());
    }
    if uses != relation_count {
        return Err("incomplete assembly occurrence mapping".into());
    }
    let mut occurrences = Vec::new();
    let mut traversed = BTreeSet::new();
    if children.is_empty() {
        for part in &input.parts {
            occurrences.push((part.solid.item, Vec::new(), None));
        }
    } else {
        let mut stack: Vec<_> = children
            .keys()
            .filter(|id| !nested.contains(id))
            .map(|&id| (id, Vec::<Move>::new(), BTreeSet::new()))
            .collect();
        while let Some((id, path, mut ancestors)) = stack.pop() {
            if path.len() > 64 || !ancestors.insert(id) || occurrences.len() > 10000 {
                return Err("assembly cycle or excessive depth/size".into());
            }
            traversed.insert(id);
            let mut found = false;
            for rep in std::iter::once(&id).chain(linked.get(&id).into_iter().flatten()) {
                for &item in items.get(rep).into_iter().flatten() {
                    found = true;
                    occurrences.push((item, path.clone(), defs.get(&id).copied()));
                }
            }
            if !found && !children.contains_key(&id) {
                return Err(format!("no supported geometry on occurrence #{id}"));
            }
            for &(child, tr) in children.get(&id).into_iter().flatten() {
                let mut next = path.clone();
                next.push(tr);
                stack.push((child, next, ancestors.clone()))
            }
        }
        if children.keys().any(|id| !traversed.contains(id))
            || input
                .parts
                .iter()
                .any(|p| !occurrences.iter().any(|v| v.0 == p.solid.item))
        {
            return Err("unresolved assembly graph".into());
        }
        occurrences.reverse();
    }
    let mut points = Vec::new();
    let mut ids = BTreeMap::new();
    let mut bodies = Vec::new();
    let mut labels = Vec::new();
    let materials = material::read(&ex);
    let mut cache = BTreeMap::new();
    let mut patches = BTreeMap::<Vec<usize>, Vec<[usize; 3]>>::new();
    for (item, path, definition) in occurrences {
        let part = input
            .parts
            .iter()
            .find(|p| p.solid.item == item)
            .ok_or("missing solid")?;
        let mat = materials
            .iter()
            .find(|m| match &m.target {
                material::Target::Definition(d) => Some(*d) == definition,
                material::Target::Items { items, .. } => items.contains(&item),
            })
            .and_then(|m| m.name.as_deref())
            .unwrap_or(&part.solid.name);
        labels.push(format!(
            "part_{}_{}_{}",
            labels.len() + 1,
            item,
            mat.replace(['"', '\r', '\n'], "_")
        ));
        let skin = match cache.entry(item) {
            std::collections::btree_map::Entry::Vacant(e) => {
                e.insert(tessellate(part, chord, size)?)
            }
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
        };
        let mut local = Vec::new();
        for mut p in skin.points.iter().copied() {
            for tr in path.iter().rev() {
                p = tr.apply(p)
            }
            let key = p.map(|x| if x == 0. { 0 } else { x.to_bits() });
            local.push(*ids.entry(key).or_insert_with(|| {
                points.push(p);
                points.len() - 1
            }));
        }
        let mut by_face = BTreeMap::<u32, Vec<[usize; 3]>>::new();
        for &(tri, tag) in &skin.triangles {
            by_face.entry(tag).or_default().push(tri.map(|i| local[i]))
        }
        let mut shell = Vec::new();
        for (tag, mut tris) in by_face {
            let set: Vec<_> = tris
                .iter()
                .flatten()
                .copied()
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            if let Some(first) = patches.get(&set) {
                if boundary(first) != boundary(&tris) {
                    return Err("mismatched interface boundary".into());
                }
                let [a, b, c] = first[0].map(|i| points[i]);
                if set
                    .iter()
                    .all(|&i| rmesh_predicates::orient3d(a, b, c, points[i]) == 0.)
                {
                    tris = first.clone()
                }
            } else {
                patches.insert(set, tris.clone());
            }
            shell.extend(tris.into_iter().map(|t| (t, tag)))
        }
        bodies.push(shell);
    }
    let r = rmesh_cdt::volume::partition_components(points, &bodies, budget)?;
    let mut model = Model::regions(&r).map_err(|e| e.to_string())?;
    for (i, name) in labels.into_iter().enumerate() {
        model.names.insert((3, i + 1), name);
    }
    Ok(model)
}
