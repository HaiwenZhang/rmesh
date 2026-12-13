//! Conforming midpoint subdivision, sharing each new vertex across incident cells.
use rmesh_core::{Mesh, Result};
use rmesh_predicates::{orient2d, orient3d};
use std::collections::BTreeMap;
pub fn uniform<const N: usize>(mesh: &Mesh<N>) -> Result<Mesh<N>> {
    let mut points = mesh.points().to_vec();
    let mut ids = BTreeMap::new();
    let mut mid = |a: usize, b: usize| {
        *ids.entry((a.min(b), a.max(b))).or_insert_with(|| {
            let v = std::array::from_fn(|i| (points[a][i] + points[b][i]) * 0.5);
            points.push(v);
            points.len() - 1
        })
    };
    let mut cells = Vec::new();
    for t in mesh.cells() {
        let (a, b, c) = (t[0], t[1], t[2]);
        let (e, f, g) = (mid(a, b), mid(b, c), mid(c, a));
        if N == 3 {
            for tri in [[a, e, g], [b, f, e], [c, g, f], [e, f, g]] {
                cells.push(std::array::from_fn(|i| tri[i]))
            }
        } else {
            let d = t[3];
            let (h, j, k) = (mid(a, d), mid(b, d), mid(c, d));
            // Split the central octahedron along the e-k diagonal.
            for tet in [
                [a, e, g, h],
                [b, e, f, j],
                [c, g, f, k],
                [d, h, j, k],
                [e, k, g, h],
                [e, k, h, j],
                [e, k, j, f],
                [e, k, f, g],
            ] {
                cells.push(std::array::from_fn(|i| tet[i]))
            }
        }
    }
    for t in &mut cells {
        let v = t.map(|i| points[i]);
        let s = if N == 3 {
            orient2d(v[0], v[1], v[2])
        } else {
            orient3d(v[0], v[1], v[2], v[3])
        };
        if s == 0. {
            return Err("collapsed child cell");
        }
        if s < 0. {
            t.swap(0, 1)
        }
    }
    Mesh::new(points, cells)
}

mod mixed;
pub use mixed::hybrid;
pub mod adaptive;
