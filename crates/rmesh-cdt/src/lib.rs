//! Simple polygon CDT. The input is a single ordered ring without a repeated endpoint.
use rmesh_core::{Point, Result, TriMesh, check_points};
use rmesh_predicates::{incircle, orient2d as turn};
use std::collections::BTreeMap;
fn on(a: Point, b: Point, q: Point) -> bool {
    (0..2).all(|i| q[i] >= a[i].min(b[i]) && q[i] <= a[i].max(b[i]))
}
fn intersect(a: Point, b: Point, c: Point, d: Point) -> bool {
    let (x, y, z, w) = (turn(a, b, c), turn(a, b, d), turn(c, d, a), turn(c, d, b));
    (x == 0. && on(a, b, c))
        || (y == 0. && on(a, b, d))
        || (z == 0. && on(c, d, a))
        || (w == 0. && on(c, d, b))
        || (x * y < 0. && z * w < 0.)
}
pub fn polygon(p: Vec<Point>) -> Result<TriMesh> {
    check_points(&p, true)?;
    let n = p.len();
    if n < 3 {
        return Err("polygon needs at least three points");
    }
    for i in 0..n {
        let (a, b, c) = (p[i], p[(i + 1) % n], p[(i + 2) % n]);
        if turn(a, b, c) == 0. && !on(a, c, b) {
            return Err("overlapping edges");
        }
        for j in i + 2..n {
            if i == 0 && j == n - 1 {
                continue;
            }
            if intersect(a, b, p[j], p[(j + 1) % n]) {
                return Err("self-intersecting ring");
            }
        }
    }
    let k = (0..n)
        .min_by(|&i, &j| {
            p[i][0]
                .total_cmp(&p[j][0])
                .then(p[i][1].total_cmp(&p[j][1]))
        })
        .ok_or("empty ring")?;
    let mut ring: Vec<_> = (0..n).collect();
    if turn(p[(k + n - 1) % n], p[k], p[(k + 1) % n]) < 0. {
        ring.reverse()
    }
    let mut cells = Vec::new();
    while ring.len() > 3 {
        let m = ring.len();
        let mut ear = None;
        for i in 0..m {
            let tri = [ring[(i + m - 1) % m], ring[i], ring[(i + 1) % m]];
            let [a, b, c] = tri.map(|j| p[j]);
            if turn(a, b, c) > 0.
                && !ring.iter().any(|&j| {
                    !tri.contains(&j)
                        && turn(a, b, p[j]) >= 0.
                        && turn(b, c, p[j]) >= 0.
                        && turn(c, a, p[j]) >= 0.
                })
            {
                cells.push(tri);
                ear = Some(i);
                break;
            }
        }
        ring.remove(ear.ok_or("no ear found")?);
    }
    cells.push([ring[0], ring[1], ring[2]]);
    // Only interior edges occur twice. Strict circle tests avoid tie cycles.
    loop {
        let mut edges = BTreeMap::new();
        let mut changed = false;
        'scan: for i in 0..cells.len() {
            let t = cells[i];
            for k in 0..3 {
                let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
                if let Some((j, d)) = edges.insert((a.min(b), a.max(b)), (i, c))
                    && turn(p[c], p[d], p[b]) > 0.
                    && turn(p[d], p[c], p[a]) > 0.
                    && incircle(p[a], p[b], p[c], p[d]) > 0.
                {
                    cells[i] = [c, d, b];
                    cells[j] = [d, c, a];
                    changed = true;
                    break 'scan;
                }
            }
        }
        if !changed {
            break;
        }
    }
    TriMesh::new(p, cells)
}

/// Closed triangular surfaces and conforming Delaunay tetrahedralization.
pub mod volume;

/// Disjoint, possibly nested rings. Even-odd parity excludes holes. Missing
/// constraints are recovered by splitting, never by deleting an input edge.
pub fn rings(rings: &[Vec<Point>], budget: usize) -> Result<TriMesh> {
    use std::collections::{BTreeSet, VecDeque};
    let mut points = Vec::new();
    let mut locks = BTreeSet::<[usize; 2]>::new();
    for ring in rings {
        polygon(ring.clone())?;
        let offset = points.len();
        for i in 0..ring.len() {
            let j = (i + 1) % ring.len();
            for &[u, v] in &locks {
                if u < offset && intersect(points[u], points[v], ring[i], ring[j]) {
                    return Err("rings intersect or touch");
                }
            }
            locks.insert([offset + i.min(j), offset + i.max(j)]);
        }
        points.extend_from_slice(ring)
    }
    for step in 0..=budget {
        let dt = rmesh_delaunay::triangulate(points.clone())?;
        let faces = rmesh_topology::facets(&dt)?;
        let edge = |f: &rmesh_topology::Face| {
            let mut e = [f.nodes[0], f.nodes[1]];
            e.sort_unstable();
            e
        };
        let present: BTreeSet<_> = faces.iter().map(edge).collect();
        if let Some(&[a, b]) = locks.difference(&present).next() {
            if step == budget {
                break;
            }
            let i = points.len();
            let q = std::array::from_fn(|k| (points[a][k] + points[b][k]) * 0.5);
            points.push(q);
            locks.remove(&[a, b]);
            locks.insert([a, i]);
            locks.insert([b, i]);
            continue;
        }
        let n = dt.cells().len();
        let mut g = vec![Vec::new(); n + 1];
        for f in faces {
            let (a, b) = (f.owner, f.neighbour.unwrap_or(n));
            let flip = locks.contains(&edge(&f));
            g[a].push((b, flip));
            g[b].push((a, flip));
        }
        let mut q = VecDeque::from([(n, false)]);
        let mut parity = vec![None; n + 1];
        parity[n] = Some(false);
        while let Some((a, s)) = q.pop_front() {
            for &(b, f) in &g[a] {
                match parity[b] {
                    None => {
                        parity[b] = Some(s ^ f);
                        q.push_back((b, s ^ f))
                    }
                    Some(t) if t != s ^ f => return Err("inconsistent ring parity"),
                    _ => {}
                }
            }
        }
        let cells = dt
            .cells()
            .iter()
            .zip(parity)
            .filter_map(|(&t, s)| (s == Some(true)).then_some(t))
            .collect();
        let result = TriMesh::new(points, cells)?;
        let boundary: BTreeSet<_> = rmesh_topology::facets(&result)?
            .iter()
            .filter(|f| f.neighbour.is_none())
            .map(edge)
            .collect();
        if boundary != locks {
            return Err("ring coverage mismatch");
        }
        return Ok(result);
    }
    Err("ring recovery exhausted budget")
}
