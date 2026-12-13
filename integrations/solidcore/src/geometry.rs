//! Geometric queries delegated to SolidCore.
use super::{Part, Result};
use rmesh_io::model::Model;
use std::collections::{BTreeMap, BTreeSet};
type P = [f64; 3];

pub struct Sizing {
    pub base: f64,
    pub balls: Vec<[f64; 5]>,
    pub samples: Vec<(P, f64)>,
}
impl Sizing {
    pub fn new(part: &Part, base: f64, balls: Vec<[f64; 5]>, angle: Option<f64>) -> Result<Self> {
        if !base.is_finite()
            || base <= 0.
            || balls
                .iter()
                .any(|b| b.iter().any(|x| !x.is_finite()) || b[3] <= 0. || b[4] <= 0.)
        {
            return Err("invalid size field".into());
        }
        let mut samples = Vec::new();
        if let Some(deg) = angle {
            if !(0. < deg && deg <= 90.) {
                return Err("curvature angle must be in (0,90]".into());
            }
            let (b, order) = solidcore_ops::Body::from_record(&part.solid.brep, false)
                .map_err(|e| format!("{e:?}"))?;
            let points = b
                .face_internal_points(&order)
                .map_err(|e| format!("{e:?}"))?;
            for (i, p) in points.into_iter().enumerate() {
                let k = b
                    .face_principal_curvatures_at(&order, i, p)
                    .map_err(|e| format!("{e:?}"))?
                    .ok_or_else(|| format!("no curvature on face {i}"))?;
                let curvature = k.k1.abs().max(k.k2.abs());
                if curvature > 0. {
                    let h = (2. * (deg.to_radians() * 0.5).sin() / curvature).min(base);
                    samples.push((p, h));
                    // Extend the face sample to its trim vertices to avoid a single
                    // small island on long constant-curvature faces.
                    for edges in b.face_loops(&order, i).map_err(|e| format!("{e:?}"))? {
                        for j in edges {
                            samples
                                .push((b.edge_middle(&order, j).map_err(|e| format!("{e:?}"))?, h))
                        }
                    }
                }
            }
        }
        Ok(Self {
            base,
            balls,
            samples,
        })
    }
    pub fn at(&self, p: P) -> f64 {
        let mut h = self.base;
        for &[x, y, z, r, inside] in &self.balls {
            let d = rmesh_geometry::distance2(p, [x, y, z]).sqrt();
            h = h.min(inside + 0.3 * (d - r).max(0.));
        }
        for &(q, size) in &self.samples {
            h = h.min(size + 0.25 * rmesh_geometry::distance2(p, q).sqrt())
        }
        h
    }
}

/// Return MSH 4.1 quadratic mesh, number of projected nodes and integrated volume.
pub fn elevate(
    part: &Part,
    model: &Model,
    project: bool,
    chord: f64,
) -> Result<(Model, usize, f64)> {
    let (mut high, mids) = model.quadratic().map_err(|e| e.to_string())?;
    let mut changed = 0;
    if project {
        let (body, order) = solidcore_ops::Body::from_record(&part.solid.brep, false)
            .map_err(|e| format!("{e:?}"))?;
        let mut owners = BTreeMap::<usize, BTreeSet<usize>>::new();
        for e in high.elements.values().filter(|e| e.kind == 9) {
            let matches: Vec<_> = part
                .solid
                .face_origin
                .iter()
                .enumerate()
                .filter(|(_, t)| **t == e.entity.1 as u64)
                .map(|(i, _)| i)
                .collect();
            if matches.len() != 1 {
                return Err("ambiguous or missing original STEP face".into());
            }
            for &mid in &e.nodes[3..] {
                owners.entry(mid).or_default().insert(matches[0]);
            }
        }
        for (id, set) in owners {
            let node = high.nodes.get_mut(&id).ok_or("missing edge point")?;
            let mut faces: Vec<_> = set.iter().copied().collect();
            let mut edges = Vec::new();
            if faces.len() > 1 {
                let mut common = None::<BTreeSet<usize>>;
                for &face in &faces {
                    let ids: BTreeSet<_> = body
                        .face_loops(&order, face)
                        .map_err(|e| format!("{e:?}"))?
                        .into_iter()
                        .flatten()
                        .collect();
                    common = Some(if let Some(old) = common {
                        old.intersection(&ids).copied().collect()
                    } else {
                        ids
                    });
                }
                edges = common.unwrap_or_default().into_iter().collect();
                if edges.is_empty() {
                    return Err(format!("no common CAD edge at node {id}"));
                }
                faces.clear();
            }
            let foot = body
                .closest_to_point(&order, &faces, &edges, node.xyz)
                .map_err(|e| format!("projection {id}: {e:?}"))?
                .ok_or("projection failed")?;
            if !foot.distance.is_finite()
                || foot.distance > chord.max(part.solid.brep.tolerance) * 1.01
            {
                return Err(format!(
                    "projection at {id} exceeds tolerance: {}",
                    foot.distance
                ));
            }
            if foot.to != node.xyz {
                changed += 1
            }
            node.xyz = foot.to;
        }
    }
    high.recompute_bounds().map_err(|e| e.to_string())?;
    high.validate().map_err(|e| e.to_string())?;
    let mut volume = 0.;
    for (&id, e) in high.elements.iter().filter(|(_, e)| e.kind == 11) {
        let xyz = std::array::from_fn(|i| high.nodes[&e.nodes[i]].xyz);
        volume += rmesh_quality::tet10_measure(xyz)
            .map_err(|e| format!("element {id}: {e}"))?
            .0;
    }
    if mids.is_empty() {
        return Err("no quadratic edges".into());
    }
    Ok((high, changed, volume))
}
