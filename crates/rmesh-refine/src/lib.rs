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

/// Conforming all-hex barycentric subdivision. Every tetrahedron contributes
/// four trilinear hexes. No external topology or geometric projection is used.
pub fn all_hex(mesh: &rmesh_core::TetMesh) -> Result<rmesh_hybrid::HybridMesh> {
    hex_subdivision(mesh).map(|(m, _)| m)
}
pub type CenterMap = BTreeMap<Vec<usize>, usize>;
/// New node ID by sorted set of source corner indices, for label inheritance.
pub fn hex_subdivision(
    mesh: &rmesh_core::TetMesh,
) -> Result<(rmesh_hybrid::HybridMesh, CenterMap)> {
    use rmesh_hybrid::{Cell, HybridMesh};
    let mut points = mesh.points().to_vec();
    let mut ids = BTreeMap::new();
    let mut center = |v: &[usize]| {
        let mut key = v.to_vec();
        key.sort_unstable();
        *ids.entry(key.clone()).or_insert_with(|| {
            let q = std::array::from_fn(|j| {
                key.iter().map(|&i| mesh.points()[i][j]).sum::<f64>() / key.len() as f64
            });
            points.push(q);
            points.len() - 1
        })
    };
    let mut cells = Vec::new();
    for &[a, b, c, d] in mesh.cells() {
        if orient3d(
            mesh.points()[a],
            mesh.points()[b],
            mesh.points()[c],
            mesh.points()[d],
        ) <= 0.
        {
            return Err("inverted source tetrahedron");
        }
        let o = center(&[a, b, c, d]);
        for [u, v, w, x] in [[a, b, c, d], [b, a, d, c], [c, d, a, b], [d, c, b, a]] {
            cells.push(Cell::Hexahedron([
                u,
                center(&[u, v]),
                center(&[u, v, w]),
                center(&[u, w]),
                center(&[u, x]),
                center(&[u, v, x]),
                o,
                center(&[u, w, x]),
            ]));
        }
    }
    Ok((HybridMesh::new(points, cells)?, ids))
}

mod aligned;
pub use aligned::aligned_hex;
