//! A sequential Laplacian sweep. Freeze the boundary and reject local quality loss.
use rmesh_core::{Mesh, Result};
use rmesh_geometry::centroid;
use rmesh_quality::mean_ratio;
use rmesh_topology::facets;
use std::collections::BTreeSet;
pub fn smooth<const N: usize>(m: &Mesh<N>) -> Result<Mesh<N>> {
    let mut p = m.points().to_vec();
    let mut frozen = vec![false; p.len()];
    for f in facets(m)? {
        if f.neighbour.is_none() {
            for j in f.nodes {
                frozen[j] = true
            }
        }
    }
    let mut star = vec![Vec::new(); p.len()];
    for c in m.cells() {
        for &j in c {
            star[j].push(c)
        }
    }
    for (i, incident) in star.iter().enumerate() {
        if frozen[i] || incident.is_empty() {
            continue;
        }
        let ids: BTreeSet<_> = incident
            .iter()
            .flat_map(|c| c.iter().copied())
            .filter(|&j| j != i)
            .collect();
        let neighbours: Vec<_> = ids.iter().map(|&j| p[j]).collect();
        let new = centroid(&neighbours).ok_or("empty vertex star")?;
        let score = |q| {
            incident.iter().try_fold(1f64, |s, c| {
                mean_ratio(&c.map(|j| if j == i { q } else { p[j] })).map(|v| v.min(s))
            })
        };
        let before = score(p[i])?;
        if score(new).is_ok_and(|after| after > before) {
            p[i] = new
        }
    }
    Mesh::new(p, m.cells().to_vec())
}
mod flips;
pub use flips::{FlipStats, improve_dihedrals, remove_slivers, remove_slivers_with};
pub use flips::{relax_delaunay, repair_angles_with, repair_interior};
