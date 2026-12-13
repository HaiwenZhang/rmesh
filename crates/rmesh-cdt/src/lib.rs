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
