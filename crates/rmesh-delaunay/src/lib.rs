//! Incremental Delaunay triangulation with an explicit convex hull.
//! Batch 3D insertion walks face adjacency and traverses the local conflict component.
mod local;
pub use local::Incremental;
use rmesh_core::{Mesh, Point, Result, TetMesh, TriMesh, check_points};
use rmesh_predicates::{in_open_sphere, incircle, orient2d, orient3d, orientation_sign};
use std::collections::BTreeMap;

fn orientation<const N: usize>(p: &[Point], c: [usize; N]) -> f64 {
    let v = c.map(|i| p[i]);
    if N == 3 {
        orient2d(v[0], v[1], v[2])
    } else {
        orient3d(v[0], v[1], v[2], v[3])
    }
}
fn build<const N: usize>(p: Vec<Point>) -> Result<Mesh<N>> {
    check_points(&p, N == 3)?;
    if p.len() < N {
        return Err("not enough points");
    }
    let mut seed = [0; N];
    seed[1] = 1;
    seed[2] = (2..p.len())
        .find(|&i| {
            (0..3).any(|j| {
                let project = |v: Point| [v[j], v[(j + 1) % 3], 0.];
                orient2d(project(p[0]), project(p[1]), project(p[i])) != 0.
            })
        })
        .ok_or("collinear input")?;
    if N == 4 {
        seed[3] = (2..p.len())
            .find(|&i| orient3d(p[0], p[1], p[seed[2]], p[i]) != 0.)
            .ok_or("coplanar input")?;
    }
    if orientation(&p, seed) < 0. {
        seed.swap(0, 1)
    }
    let mut cells = vec![seed];
    let mut hull = Hull::new();
    toggle_cell(&mut hull, seed);
    for (id, &q) in p.iter().enumerate() {
        if seed.contains(&id) {
            continue;
        }
        cells = insert_cell(&p, cells, id, q, &mut hull)?;
    }
    Mesh::new(p, cells)
}
pub fn triangulate(p: Vec<Point>) -> Result<TriMesh> {
    build(p)
}
pub fn tetrahedralize(p: Vec<Point>) -> Result<TetMesh> {
    local::generate(p)
}

/// Morton order improves point location locality. The returned connectivity
/// uses the original node IDs. Ties on cospherical sets may differ.
pub fn tetrahedralize_morton(points: Vec<Point>) -> Result<TetMesh> {
    check_points(&points, false)?;
    let lo: Point =
        std::array::from_fn(|i| points.iter().map(|p| p[i]).fold(f64::INFINITY, f64::min));
    let hi: Point = std::array::from_fn(|i| {
        points
            .iter()
            .map(|p| p[i])
            .fold(f64::NEG_INFINITY, f64::max)
    });
    let mut order: Vec<_> = (0..points.len()).collect();
    order.sort_by_cached_key(|&j| {
        let v: [u64; 3] = std::array::from_fn(|k| {
            if hi[k] == lo[k] {
                0
            } else {
                ((points[j][k] - lo[k]) / (hi[k] - lo[k]) * 65536.).min(65535.) as u64
            }
        });
        let mut code = 0u64;
        for k in (0..16).rev() {
            for x in v {
                code = 2 * code + ((x >> k) & 1);
            }
        }
        code
    });
    let m = tetrahedralize(order.iter().map(|&i| points[i]).collect())?;
    TetMesh::new(
        points,
        m.cells().iter().map(|t| t.map(|i| order[i])).collect(),
    )
}

type Hull<const N: usize> = BTreeMap<[usize; N], ([usize; N], usize)>;
// Symmetric difference of facets. Use a sentinel so the key is independent
// of the insertion order, including when the initial simplex skips points.
fn toggle_cell<const N: usize>(map: &mut Hull<N>, c: [usize; N]) {
    for k in 0..N {
        let mut key = c;
        key[k] = usize::MAX;
        key.sort_unstable();
        if map.remove(&key).is_none() {
            map.insert(key, (c, k));
        }
    }
}
fn side<const N: usize>(p: &[Point], c: [usize; N]) -> std::cmp::Ordering {
    let v = c.map(|j| p[j]);
    if N == 3 {
        orient2d(v[0], v[1], v[2])
            .partial_cmp(&0.)
            .unwrap_or(std::cmp::Ordering::Equal)
    } else {
        orientation_sign(v[0], v[1], v[2], v[3])
    }
}
fn insert_cell<const N: usize>(
    p: &[Point],
    mut cells: Vec<[usize; N]>,
    id: usize,
    q: Point,
    hull: &mut Hull<N>,
) -> Result<Vec<[usize; N]>> {
    // A candidate cone exists exactly where the two incident conflict flags
    // differ. First collect visible hull facets (conflicting exterior cells).
    let mut front = Hull::new();
    for (&key, &(mut c, k)) in hull.iter() {
        let original = c;
        c[k] = id;
        if side(p, c).is_lt() {
            front.insert(key, (original, k));
        }
    }
    cells.retain(|&c| {
        let v = c.map(|i| p[i]);
        let bad = if N == 3 {
            incircle(v[0], v[1], v[2], q) > 0.
        } else {
            in_open_sphere(v[0], v[1], v[2], v[3], q)
        };
        if bad {
            toggle_cell(&mut front, c);
            toggle_cell(hull, c)
        }
        !bad
    });
    let old = cells.len();
    for (mut c, k) in front.into_values() {
        c[k] = id;
        match side(p, c) {
            std::cmp::Ordering::Equal => continue,
            std::cmp::Ordering::Less => c.swap(0, 1),
            _ => {}
        }
        toggle_cell(hull, c);
        cells.push(c);
    }
    if old == cells.len() {
        return Err("point insertion failed");
    }
    Ok(cells)
}
/// Extend a full convex-hull Delaunay mesh. Never pass an already carved domain.
pub fn insert_point(m: &TetMesh, q: Point) -> Result<TetMesh> {
    let mut p = m.points().to_vec();
    let id = p.len();
    p.push(q);
    check_points(&p, false)?;
    let mut hull = Hull::new();
    for &c in m.cells() {
        toggle_cell(&mut hull, c)
    }
    let cells = insert_cell(&p, m.cells().to_vec(), id, q, &mut hull)?;
    TetMesh::new(p, cells)
}

#[cfg(test)]
mod insertion_tests {
    use super::*;
    #[test]
    fn incremental_matches_rebuilt_hull_and_empty_spheres() {
        let mut state = 17u64;
        let mut points = vec![
            [0.; 3],
            [1., 0., 0.],
            [2., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
        ];
        for _ in 0..35 {
            points.push(std::array::from_fn(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                ((state >> 32) as i32 as f64) / 2147483648.
            }));
        }
        let all = tetrahedralize(points.clone()).unwrap();
        let mut incremental = tetrahedralize(points[..5].to_vec()).unwrap();
        for &q in &points[5..] {
            incremental = insert_point(&incremental, q).unwrap()
        }
        assert_eq!(all, incremental);
        for t in all.cells() {
            let [a, b, c, d] = all.vertices(t);
            assert!(orient3d(a, b, c, d) > 0.);
            for &q in &points {
                assert!(rmesh_predicates::insphere(a, b, c, d, q) <= 0.)
            }
        }
    }
}
