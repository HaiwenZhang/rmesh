use rmesh_core::{Point, Result};
use rmesh_hybrid::{Cell::*, HybridMesh};
use rmesh_predicates::orient3d;
use std::collections::BTreeMap;
struct Split {
    points: Vec<Point>,
    ids: BTreeMap<Vec<usize>, usize>,
}
impl Split {
    // Shared edges and faces always sum their vertices in the same order.
    fn center(&mut self, v: &[usize]) -> usize {
        let mut key = v.to_vec();
        key.sort_unstable();
        if let Some(&id) = self.ids.get(&key) {
            return id;
        }
        let p = std::array::from_fn(|i| {
            key.iter().map(|&j| self.points[j][i]).sum::<f64>() / v.len() as f64
        });
        let id = self.points.len();
        self.points.push(p);
        self.ids.insert(key, id);
        id
    }
    fn tri(&mut self, [a, b, c]: [usize; 3]) -> [[usize; 3]; 4] {
        let (e, f, g) = (
            self.center(&[a, b]),
            self.center(&[b, c]),
            self.center(&[c, a]),
        );
        [[a, e, g], [e, b, f], [g, f, c], [e, f, g]]
    }
    fn quad(&mut self, v: [usize; 4]) -> [[usize; 4]; 4] {
        let m = self.center(&v);
        let e = std::array::from_fn::<_, 4, _>(|i| self.center(&[v[i], v[(i + 1) % 4]]));
        std::array::from_fn(|i| [v[i], e[i], m, e[(i + 3) % 4]])
    }
}
/// Conforming whole-mesh refinement. Each pyramid gives six pyramids and four tetrahedra.
pub fn hybrid(m: &HybridMesh) -> Result<HybridMesh> {
    let mut s = Split {
        points: m.points().to_vec(),
        ids: BTreeMap::new(),
    };
    let mut cells = Vec::new();
    for &cell in m.cells() {
        match cell {
            Triangle(t) => cells.extend(s.tri(t).map(Triangle)),
            Quadrangle(q) => cells.extend(s.quad(q).map(Quadrangle)),
            Prism([a, b, c, d, e, f]) => {
                let lo = s.tri([a, b, c]);
                let hi = s.tri([d, e, f]);
                let mid = s.tri_keys([a, b, c], [d, e, f]);
                for i in 0..4 {
                    for (bottom, top) in [(lo[i], mid[i]), (mid[i], hi[i])] {
                        cells.push(Prism([
                            bottom[0], bottom[1], bottom[2], top[0], top[1], top[2],
                        ]));
                    }
                }
            }
            Hexahedron([a, b, c, d, e, f, g, h]) => {
                let lo = s.quad([a, b, c, d]);
                let hi = s.quad([e, f, g, h]);
                let u = [a, b, c, d];
                let v = [e, f, g, h];
                let corners = std::array::from_fn::<_, 4, _>(|i| s.center(&[u[i], v[i]]));
                let sides = std::array::from_fn::<_, 4, _>(|i| {
                    let j = (i + 1) % 4;
                    s.center(&[u[i], u[j], v[i], v[j]])
                });
                let center = s.center(cell.nodes());
                for i in 0..4 {
                    let mid = [corners[i], sides[i], center, sides[(i + 3) % 4]];
                    for ([a, b, c, d], [e, f, g, h]) in [(lo[i], mid), (mid, hi[i])] {
                        cells.push(Hexahedron([a, b, c, d, e, f, g, h]))
                    }
                }
            }
            Pyramid([a, b, c, d, tip]) => {
                let base = [a, b, c, d];
                let q = s.quad(base);
                let center = q[0][2];
                let r = base.map(|i| s.center(&[i, tip]));
                for i in 0..4 {
                    let [a, b, c, d] = q[i];
                    cells.push(Pyramid([a, b, c, d, r[i]]));
                    cells.push(Tetrahedron([center, b, r[i], r[(i + 1) % 4]]));
                }
                let [e, f, g, h] = r;
                cells.push(Pyramid([e, f, g, h, tip]));
                cells.push(Pyramid([e, h, g, f, center]));
            }
            Tetrahedron([a, b, c, d]) => {
                let [e, f, g] = s.tri([a, b, c])[3];
                let [h, j, k] = [a, b, c].map(|i| s.center(&[i, d]));
                cells.extend(
                    [
                        [a, e, g, h],
                        [b, e, f, j],
                        [c, g, f, k],
                        [d, h, j, k],
                        [e, k, g, h],
                        [e, k, h, j],
                        [e, k, j, f],
                        [e, k, f, g],
                    ]
                    .map(Tetrahedron),
                )
            }
        }
    }
    for cell in &mut cells {
        if let Tetrahedron(t) = cell {
            let [a, b, c, d] = t.map(|i| s.points[i]);
            if orient3d(a, b, c, d) < 0. {
                t.swap(0, 1)
            }
        }
    }
    HybridMesh::new(s.points, cells)
}
impl Split {
    fn tri_keys(&mut self, u: [usize; 3], v: [usize; 3]) -> [[usize; 3]; 4] {
        let [a, b, c] = std::array::from_fn(|i| self.center(&[u[i], v[i]]));
        let [e, f, g] = std::array::from_fn(|i| {
            let j = (i + 1) % 3;
            self.center(&[u[i], u[j], v[i], v[j]])
        });
        [[a, e, g], [e, b, f], [g, f, c], [e, f, g]]
    }
}
