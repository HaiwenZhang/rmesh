//! Greedy, quality-ranked matching of adjacent triangles into convex quads.
use rmesh_core::{Result, TriMesh};
use rmesh_geometry::distance2;
use rmesh_hybrid::{Cell, HybridMesh};
use rmesh_predicates::orient2d;
use rmesh_topology::facets;
pub fn merge(mesh: &TriMesh, min_quality: f64) -> Result<HybridMesh> {
    if !(0.0..=1.).contains(&min_quality) {
        return Err("threshold outside 0..1");
    }
    let mut candidates = Vec::new();
    for f in facets(mesh)? {
        let Some(j) = f.neighbour else { continue };
        let opposite = |i: usize| {
            mesh.cells()[i]
                .iter()
                .find(|k| !f.nodes.contains(k))
                .copied()
                .ok_or("bad triangle")
        };
        let ids = [f.nodes[0], opposite(j)?, f.nodes[1], opposite(f.owner)?];
        let p = ids.map(|k| mesh.points()[k]);
        let turns =
            std::array::from_fn::<_, 4, _>(|i| orient2d(p[i], p[(i + 1) % 4], p[(i + 2) % 4]));
        if turns.iter().any(|x| *x <= 0.) {
            continue;
        }
        let q = turns.iter().sum::<f64>()
            / (0..4).map(|i| distance2(p[i], p[(i + 1) % 4])).sum::<f64>();
        if q >= min_quality {
            candidates.push((q, f.owner, j, ids))
        }
    }
    candidates.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut taken = vec![false; mesh.cells().len()];
    let mut cells = Vec::new();
    for (_, i, j, ids) in candidates {
        if !taken[i] && !taken[j] {
            cells.push(Cell::Quadrangle(ids));
            taken[i] = true;
            taken[j] = true;
        }
    }
    for (i, &tri) in mesh.cells().iter().enumerate() {
        if !taken[i] {
            cells.push(Cell::Triangle(tri))
        }
    }
    HybridMesh::new(mesh.points().to_vec(), cells)
}
