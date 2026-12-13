//! Greedy, quality-ranked matching of adjacent triangles into convex quads.
use rmesh_core::{Result, TriMesh};
use rmesh_geometry::distance2;
use rmesh_hybrid::{Cell, HybridMesh};
use rmesh_predicates::orient2d;
use rmesh_topology::facets;
pub fn merge(mesh: &TriMesh, min_quality: f64) -> Result<HybridMesh> {
    merge_field(mesh, min_quality, |_| None)
}
/// Rank convex pairs by their alignment with a local fourfold cross field.
/// The field returns the first axis angle in radians at the cell centroid.
pub fn merge_field(
    mesh: &TriMesh,
    min_quality: f64,
    field: impl Fn([f64; 3]) -> Option<f64>,
) -> Result<HybridMesh> {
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
            let mut score = q;
            if let Some(theta) = field(rmesh_geometry::centroid(&p).ok_or("bad quad")?) {
                if !theta.is_finite() {
                    return Err("invalid field angle");
                }
                let alignment = (0..4)
                    .map(|k| {
                        let a = p[k];
                        let b = p[(k + 1) % 4];
                        (4. * ((b[1] - a[1]).atan2(b[0] - a[0]) - theta)).cos()
                    })
                    .sum::<f64>()
                    / 4.;
                score *= 0.55 + 0.45 * alignment;
            }
            candidates.push((score, f.owner, j, ids))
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

/// Interpolate samples [x, y, angle in degrees] in fourfold angle space.
/// Shared edge midpoints close every unmatched triangle without T-junctions.
pub fn cross_quads(mesh: &TriMesh, min_quality: f64, samples: &[[f64; 3]]) -> Result<HybridMesh> {
    if samples.is_empty() || samples.iter().flatten().any(|x| !x.is_finite()) {
        return Err("expected finite cross field samples");
    }
    let paired = merge_field(mesh, min_quality, |q| {
        let mut u = 0.;
        let mut v = 0.;
        for &[x, y, angle] in samples {
            let (s, c) = (4. * angle.to_radians()).sin_cos();
            let d = ((q[0] - x).powi(2) + (q[1] - y).powi(2)).max(1e-24);
            u += c / d;
            v += s / d;
        }
        Some(v.atan2(u) * 0.25)
    })?;
    if paired
        .cells()
        .iter()
        .all(|c| matches!(c, Cell::Quadrangle(_)))
    {
        return Ok(paired);
    }
    let mut p = paired.points().to_vec();
    let mut mids = std::collections::BTreeMap::new();
    let mut cells = vec![];
    for c in paired.cells() {
        let ids = c.nodes();
        let center = rmesh_geometry::centroid(&ids.iter().map(|&i| p[i]).collect::<Vec<_>>())
            .ok_or("bad cell")?;
        let k = p.len();
        p.push(center);
        let mut mid = vec![];
        for i in 0..ids.len() {
            let a = ids[i];
            let b = ids[(i + 1) % ids.len()];
            mid.push(*mids.entry((a.min(b), a.max(b))).or_insert_with(|| {
                p.push(std::array::from_fn(|j| (p[a][j] + p[b][j]) * 0.5));
                p.len() - 1
            }));
        }
        for (i, &a) in ids.iter().enumerate() {
            cells.push(Cell::Quadrangle([
                a,
                mid[i],
                k,
                mid[(i + ids.len() - 1) % ids.len()],
            ]))
        }
    }
    HybridMesh::new(p, cells)
}
