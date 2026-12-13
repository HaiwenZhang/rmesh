//! Incremental tetrahedralization. A ghost tet for each hull triangle closes
//! the adjacency graph. The infinite vertex is never passed to a predicate.
use super::*;
use std::collections::{HashMap, HashSet};
type T = [usize; 4];
type Face = [usize; 3];
const INF: usize = usize::MAX;

fn facet(t: T, k: usize) -> Face {
    let mut a = [t[(k + 1) % 4], t[(k + 2) % 4], t[(k + 3) % 4]];
    a.sort_unstable();
    a
}
#[derive(Default)]
struct Graph {
    cells: BTreeMap<usize, T>,
    adj: HashMap<Face, [usize; 2]>,
    next: usize,
    start: usize,
}
impl Graph {
    fn add(&mut self, t: T) -> Result<()> {
        let id = self.next;
        self.next += 1;
        if t[3] != INF {
            self.start = id
        }
        for k in 0..4 {
            let pair = self.adj.entry(facet(t, k)).or_insert([INF; 2]);
            if pair[0] == INF {
                pair[0] = id
            } else if pair[1] == INF {
                pair[1] = id
            } else {
                return Err("nonmanifold cavity");
            }
        }
        self.cells.insert(id, t);
        Ok(())
    }
    fn remove(&mut self, id: usize) -> Result<()> {
        let t = self.cells.remove(&id).ok_or("stale cell")?;
        for k in 0..4 {
            let f = facet(t, k);
            let pair = self.adj.get_mut(&f).ok_or("missing link")?;
            if pair[0] == id {
                pair[0] = pair[1]
            } else if pair[1] != id {
                return Err("broken link");
            }
            pair[1] = INF;
            if pair[0] == INF {
                self.adj.remove(&f);
            }
        }
        Ok(())
    }
    fn across(&self, id: usize, k: usize) -> usize {
        let pair = self.adj[&facet(self.cells[&id], k)];
        if pair[0] == id { pair[1] } else { pair[0] }
    }
    fn conflicts(&self, id: usize, p: &[Point], q: usize) -> bool {
        let mut t = self.cells[&id];
        if t[3] == INF {
            let real = self.cells[&self.across(id, 3)];
            let mut c = real;
            let Some(k) = real.iter().position(|j| !t.contains(j)) else {
                return false;
            };
            c[k] = q;
            match side(p, c) {
                std::cmp::Ordering::Less => return true,
                std::cmp::Ordering::Greater => return false,
                // If q lies on the supporting plane, remove both incident
                // cells together when the finite cell's open sphere contains it.
                std::cmp::Ordering::Equal => t = real,
            }
        }
        let [a, b, c, d] = t.map(|j| p[j]);
        in_open_sphere(a, b, c, d, p[q])
    }
    fn locate(&self, p: &[Point], q: usize) -> Result<usize> {
        let mut id = self.start;
        let mut visited = HashSet::new();
        while visited.insert(id) {
            let t = self.cells[&id];
            if t[3] == INF || self.conflicts(id, p, q) {
                return Ok(id);
            }
            let Some(k) = (0..4).find(|&k| {
                let mut c = t;
                c[k] = q;
                side(p, c).is_lt()
            }) else {
                break;
            };
            id = self.across(id, k)
        }
        // Degenerate walks must never loop.
        self.cells
            .keys()
            .copied()
            .find(|&id| self.conflicts(id, p, q))
            .ok_or("no insertion cavity")
    }
    fn insert(&mut self, p: &[Point], q: usize) -> Result<()> {
        let mut todo = vec![self.locate(p, q)?];
        let mut visited = HashSet::new();
        let mut conflict = HashSet::new();
        while let Some(id) = todo.pop() {
            if !visited.insert(id) || !self.conflicts(id, p, q) {
                continue;
            }
            conflict.insert(id);
            for k in 0..4 {
                todo.push(self.across(id, k))
            }
        }
        let mut replacement = BTreeMap::new();
        for &id in &conflict {
            let t = self.cells[&id];
            for k in 0..4 {
                let other = self.across(id, k);
                if conflict.contains(&other) {
                    continue;
                }
                let f = facet(t, k);
                let mut c = t;
                if t[3] == INF && k == 3 {
                    c = self.cells[&other];
                    let j = c
                        .iter()
                        .position(|j| !f.contains(j))
                        .ok_or("invalid ghost link")?;
                    c[j] = q;
                } else {
                    c[k] = q
                }
                if c[3] != INF {
                    match side(p, c) {
                        std::cmp::Ordering::Less => c.swap(0, 1),
                        std::cmp::Ordering::Equal => return Err("flat cavity cone"),
                        _ => {}
                    }
                }
                replacement.insert(f, c);
            }
        }
        if !replacement.values().any(|c| c[3] != INF) {
            return Err("empty insertion");
        }
        for id in conflict {
            self.remove(id)?
        }
        let start = self.next;
        for c in replacement.into_values() {
            self.add(c)?
        }
        for (_, t) in self.cells.range(start..) {
            if (0..4).any(|k| self.adj[&facet(*t, k)][1] == INF) {
                return Err("open insertion cavity");
            }
        }
        Ok(())
    }
}
fn initialize(p: &[Point]) -> Result<T> {
    check_points(p, false)?;
    if p.len() < 4 {
        return Err("not enough points");
    }
    let c = (2..p.len())
        .find(|&i| {
            (0..3).any(|j| {
                let proj = |v: Point| [v[j], v[(j + 1) % 3], 0.];
                orient2d(proj(p[0]), proj(p[1]), proj(p[i])) != 0.
            })
        })
        .ok_or("collinear input")?;
    let d = (2..p.len())
        .find(|&i| !side(p, [0, 1, c, i]).is_eq())
        .ok_or("coplanar input")?;
    let mut seed = [0, 1, c, d];
    if side(p, seed).is_lt() {
        seed.swap(0, 1)
    }
    Ok(seed)
}
/// Retain point-location links across repeated insertions. Insertion consumes
/// the old state so no partially applied topology escapes on an error.
pub struct Incremental {
    p: Vec<Point>,
    g: Graph,
}
impl Incremental {
    pub fn new(p: Vec<Point>) -> Result<Self> {
        let seed = initialize(&p)?;
        let mut g = Graph::default();
        g.add(seed)?;
        for k in 0..4 {
            let [a, b, c] = facet(seed, k);
            g.add([a, b, c, INF])?
        }
        for i in 0..p.len() {
            if !seed.contains(&i) {
                g.insert(&p, i)?
            }
        }
        Ok(Self { p, g })
    }
    pub fn insert(mut self, q: Point) -> Result<Self> {
        check_points(&[q], false)?;
        if self.p.contains(&q) {
            return Err("duplicate point");
        }
        let i = self.p.len();
        self.p.push(q);
        self.g.insert(&self.p, i)?;
        Ok(self)
    }
    pub fn snapshot(&self) -> Result<TetMesh> {
        TetMesh::new(
            self.p.clone(),
            self.g
                .cells
                .values()
                .copied()
                .filter(|c| c[3] != INF)
                .collect(),
        )
    }
    pub fn into_mesh(self) -> Result<TetMesh> {
        TetMesh::new(
            self.p,
            self.g.cells.into_values().filter(|c| c[3] != INF).collect(),
        )
    }
}
pub(crate) fn generate(p: Vec<Point>) -> Result<TetMesh> {
    Incremental::new(p)?.into_mesh()
}

#[cfg(test)]
mod tests {
    use super::*;
    fn canonical(m: TetMesh) -> Vec<T> {
        let mut v = m.cells().to_vec();
        for t in &mut v {
            t.sort_unstable()
        }
        v.sort_unstable();
        v
    }
    #[test]
    fn graph_matches_full_scan_on_random_and_degenerate_sequences() {
        let mut rng = 987654321u64;
        let mut rnd = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            (rng >> 32) as usize
        };
        for n in 0..12 {
            let mut p: Vec<_> = if n % 2 == 0 {
                (0..27)
                    .map(|i| [(i % 3) as f64, ((i / 3) % 3) as f64, (i / 9) as f64])
                    .collect()
            } else {
                (0..80)
                    .map(|_| std::array::from_fn(|_| rnd() as f64 / 4294967296.))
                    .collect()
            };
            for j in 1..p.len() {
                let k = rnd() % (j + 1);
                p.swap(j, k)
            }
            let local = canonical(generate(p.clone()).unwrap());
            let full = canonical(super::super::build::<4>(p).unwrap());
            assert_eq!(local, full);
        }
    }
}
