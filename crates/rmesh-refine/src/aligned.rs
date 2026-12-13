//! Field-guided, conforming hex subdivision. One positive weight per
//! original vertex determines every edge, face and volume center. Thus
//! adjacent cells share centers and all four points on a dual face
//! satisfy the same barycentric ratio lambda_i / lambda_j = w_i / w_j.
use super::{CenterMap, hex_subdivision};
use rmesh_core::{Point, Result, TetMesh};
use rmesh_geometry::{centroid, sub};
use rmesh_hybrid::HybridMesh;
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

const EDGES: [(usize, usize); 12] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
];
// t=cos^2(theta). Minima at edges parallel or perpendicular to the field.
fn objective(mesh: &HybridMesh, dirs: &[Point]) -> (f64, Vec<Point>) {
    let mut grad = vec![[0.; 3]; mesh.points().len()];
    let mut sum = 0.;
    for (c, &d) in mesh.cells().iter().zip(dirs) {
        let ids = c.nodes();
        for (i, j) in EDGES {
            let (a, b) = (ids[i], ids[j]);
            let e = sub(mesh.points()[a], mesh.points()[b]);
            let length = dot(e, e);
            let h = dot(e, d);
            let t = h * h / length;
            sum += t * (1. - t);
            for k in 0..3 {
                let change = 2. * (1. - 2. * t) * (h * d[k] - t * e[k]) / length;
                grad[a][k] += change;
                grad[b][k] -= change;
            }
        }
    }
    (sum, grad)
}
/// Sample one preferred axis per original tetrahedron. Minimize angular
/// misalignment by bounded gradient descent with a minimum-quality guard.
pub fn aligned_hex(
    mesh: &TetMesh,
    field: impl Fn(Point) -> Point,
) -> Result<(HybridMesh, CenterMap)> {
    let (mut current, map) = hex_subdivision(mesh)?;
    let mut dirs = Vec::new();
    for t in mesh.cells() {
        let q = field(centroid(&mesh.vertices(t)).ok_or("bad tet")?);
        let len = dot(q, q).sqrt();
        if !len.is_finite() || len <= 1e-30 {
            return Err("bad field direction");
        }
        dirs.extend([q.map(|x| x / len); 4]);
    }
    let floor = 0.95 * current.report().min_quality;
    let mut w = vec![1.; mesh.points().len()];
    for _ in 0..6 {
        let (old, g) = objective(&current, &dirs);
        let mut dw = vec![0.; w.len()];
        for (ids, &j) in &map {
            let total: f64 = ids.iter().map(|&i| w[i]).sum();
            for &i in ids {
                dw[i] += dot(g[j], sub(mesh.points()[i], current.points()[j])) / total;
            }
        }
        let scale = dw.iter().map(|x| x.abs()).fold(0., f64::max);
        if scale < 1e-12 {
            break;
        }
        let mut accepted = false;
        for step in [0.18, 0.09, 0.045, 0.0225, 0.01125] {
            let next: Vec<_> = w
                .iter()
                .zip(&dw)
                .map(|(v, d)| (v - step * d / scale).clamp(0.65, 1.35))
                .collect();
            let mut p = current.points().to_vec();
            for (ids, &j) in &map {
                let total: f64 = ids.iter().map(|&i| next[i]).sum();
                p[j] = std::array::from_fn(|k| {
                    ids.iter().map(|&i| next[i] * p[i][k]).sum::<f64>() / total
                });
            }
            if let Ok(trial) = HybridMesh::new(p, current.cells().to_vec())
                && trial.report().min_quality >= floor
                && objective(&trial, &dirs).0 < old - 1e-10
            {
                current = trial;
                w = next;
                accepted = true;
                break;
            }
        }
        if !accepted {
            break;
        }
    }
    Ok((current, map))
}
