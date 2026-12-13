//! Local bistellar replacements on positively oriented tetrahedra.
//! A successful pass preserves the oriented boundary, not the Delaunay property.
use rmesh_core::{Point, Result, TetMesh};
use rmesh_geometry::signed_measure;
use rmesh_quality::{inspect, mean_ratio};
use rmesh_topology::facets;
use std::collections::{BTreeMap, BTreeSet};
type Tet = [usize; 4];
type Face = [usize; 3];
type Edge = [usize; 2];
fn key<const N: usize>(mut a: [usize; N]) -> [usize; N] {
    a.sort_unstable();
    a
}
fn sides([a, b, c, d]: Tet) -> [Face; 4] {
    [[a, c, b], [a, b, d], [b, c, d], [c, a, d]]
}
fn edges([a, b, c, d]: Tet) -> [Edge; 6] {
    [[a, b], [a, c], [a, d], [b, c], [b, d], [c, d]].map(key)
}
fn coords(p: &[Point], t: Tet) -> [Point; 4] {
    t.map(|i| p[i])
}
fn score(p: &[Point], t: Tet) -> f64 {
    mean_ratio(&coords(p, t)).unwrap_or(0.)
}
/// Outward orientation as parity relative to the sorted triple.
fn skin(cells: &[Tet]) -> Option<BTreeMap<Face, i8>> {
    let mut map = BTreeMap::new();
    for f in cells.iter().copied().flat_map(sides) {
        let [a, b, c] = f;
        let sign = if (a > b) ^ (b > c) ^ (c > a) { 1 } else { -1 };
        match map.entry(key(f)) {
            std::collections::btree_map::Entry::Vacant(e) => {
                e.insert(sign);
            }
            std::collections::btree_map::Entry::Occupied(mut e) => {
                if *e.get() != -sign {
                    return None;
                }
                e.insert(0);
            }
        }
    }
    map.retain(|_, s| *s != 0);
    Some(map)
}
#[derive(Default, Debug)]
pub struct FlipStats {
    pub two_three: usize,
    pub three_two: usize,
    pub four_four: usize,
    pub passes: usize,
    pub before: usize,
    pub after: usize,
}
struct Patch {
    old: Vec<usize>,
    new: Vec<Tet>,
    min: f64,
}
struct Pass<'a> {
    p: &'a [Point],
    ts: &'a [Tet],
    edge: BTreeMap<Edge, Vec<usize>>,
    face: BTreeMap<Face, Vec<usize>>,
    busy: BTreeSet<usize>,
    accept: &'a dyn Fn([Point; 4], f64) -> bool,
}
impl<'a> Pass<'a> {
    fn new(m: &'a TetMesh, accept: &'a dyn Fn([Point; 4], f64) -> bool) -> Self {
        let mut pass = Self {
            p: m.points(),
            ts: m.cells(),
            edge: BTreeMap::new(),
            face: BTreeMap::new(),
            busy: BTreeSet::new(),
            accept,
        };
        for (i, &t) in pass.ts.iter().enumerate() {
            for e in edges(t) {
                pass.edge.entry(e).or_default().push(i)
            }
            for f in sides(t) {
                pass.face.entry(key(f)).or_default().push(i)
            }
        }
        pass
    }
    fn consider(&self, idx: &[usize], mut new: Vec<Tet>, best: &mut Option<Patch>) {
        let old: Vec<_> = idx.iter().map(|&i| self.ts[i]).collect();
        if old.iter().flatten().any(|j| self.busy.contains(j)) {
            return;
        }
        let before = old.iter().map(|&t| score(self.p, t)).fold(1., f64::min);
        let mut min = 1f64;
        let mut sum = 0.;
        for t in &mut new {
            let Some(vol) = signed_measure(&coords(self.p, *t)) else {
                return;
            };
            if vol == 0. {
                return;
            }
            if vol < 0. {
                t.swap(0, 1)
            }
            if !(self.accept)(coords(self.p, *t), vol.abs()) {
                return;
            }
            sum += vol.abs();
            min = min.min(score(self.p, *t));
            if min <= before * (1. + 1e-10) || best.as_ref().is_some_and(|b| min <= b.min) {
                return;
            }
        }
        // No new interior face may already belong to a different cell. The
        // unchanged oriented skin and positive children exclude folded cavities.
        let old_sum: f64 = old
            .iter()
            .filter_map(|&t| signed_measure(&coords(self.p, t)))
            .sum();
        if (sum - old_sum).abs() > old_sum * 1e-10 {
            return;
        }
        let Some(surface) = skin(&old) else { return };
        if skin(&new).as_ref() != Some(&surface) {
            return;
        }
        for f in new.iter().copied().flat_map(sides).map(key) {
            if !surface.contains_key(&f)
                && self
                    .face
                    .get(&f)
                    .is_some_and(|ids| ids.iter().any(|i| !idx.contains(i)))
            {
                return;
            }
        }
        *best = Some(Patch {
            old: idx.to_vec(),
            new,
            min,
        });
    }
    fn best(&self, t: Tet) -> Option<Patch> {
        let mut best = None;
        for [a, b, c] in sides(t) {
            let face = key([a, b, c]);
            let ids = &self.face[&face];
            if ids.len() != 2 {
                continue;
            }
            let apex = |i: usize| self.ts[i].into_iter().find(|j| !face.contains(j));
            let (Some(u), Some(v)) = (apex(ids[0]), apex(ids[1])) else {
                continue;
            };
            if self.edge.contains_key(&key([u, v])) {
                continue;
            }
            self.consider(
                ids,
                vec![[a, b, u, v], [b, c, u, v], [c, a, u, v]],
                &mut best,
            )
        }
        for [u, v] in edges(t) {
            let ids = &self.edge[&[u, v]];
            if !(3..=4).contains(&ids.len()) {
                continue;
            }
            // The link of an interior edge is a closed polygon. An open
            // boundary fan cannot be replaced without changing the surface.
            let mut adj = BTreeMap::<usize, Vec<usize>>::new();
            for &id in ids {
                let mut it = self.ts[id].into_iter().filter(|&j| j != u && j != v);
                if let (Some(a), Some(b)) = (it.next(), it.next()) {
                    adj.entry(a).or_default().push(b);
                    adj.entry(b).or_default().push(a);
                }
            }
            if adj.len() != ids.len() || adj.values().any(|a| a.len() != 2) {
                continue;
            }
            let Some((&a, neighbours)) = adj.first_key_value() else {
                continue;
            };
            let (b, d) = (neighbours[0], neighbours[1]);
            if ids.len() == 3 {
                self.consider(ids, vec![[a, b, d, u], [a, b, d, v]], &mut best);
            } else {
                let Some(&c) = adj[&b].iter().find(|&&j| j != a) else {
                    continue;
                };
                if !adj[&c].contains(&d) {
                    continue;
                }
                for [x, y, z, w] in [[a, b, c, d], [b, c, d, a]] {
                    if !self.edge.contains_key(&key([x, z])) {
                        self.consider(
                            ids,
                            vec![[x, z, y, u], [x, z, u, w], [x, z, w, v], [x, z, v, y]],
                            &mut best,
                        )
                    }
                }
            }
        }
        best
    }
}
fn boundary(m: &TetMesh) -> Result<BTreeSet<Face>> {
    Ok(facets(m)?
        .into_iter()
        .filter(|f| f.neighbour.is_none())
        .map(|f| key([f.nodes[0], f.nodes[1], f.nodes[2]]))
        .collect())
}
/// Try 2-3, 3-2 and 4-4 flips below the requested mean ratio. No vertices move.
/// The cap applies to all proposed tetrahedra. Check stats.after before export.
pub fn remove_slivers(
    mesh: &TetMesh,
    target: f64,
    rounds: usize,
    max_volume: Option<f64>,
) -> Result<(TetMesh, FlipStats)> {
    if max_volume.is_some_and(|x| !x.is_finite() || x <= 0.) {
        return Err("invalid volume limit");
    }
    remove_slivers_with(mesh, target, rounds, |_, v| {
        max_volume.is_none_or(|cap| v <= cap * (1. + 1e-12))
    })
}
/// The caller can veto new cells, e.g. to preserve a local volume or radius-edge bound.
/// Only for a single material domain without protected internal faces.
pub fn remove_slivers_with(
    mesh: &TetMesh,
    target: f64,
    rounds: usize,
    accept: impl Fn([Point; 4], f64) -> bool,
) -> Result<(TetMesh, FlipStats)> {
    if !target.is_finite() || target <= 0. || target > 1. {
        return Err("invalid flip limits");
    }
    let volume = inspect(mesh)?.total_measure;
    let mut m = mesh.clone();
    let mut stats = FlipStats::default();
    for pass_no in 0..=rounds {
        let mut work: Vec<_> = m
            .cells()
            .iter()
            .copied()
            .filter_map(|t| {
                let q = score(m.points(), t);
                (q < target).then_some((q, t))
            })
            .collect();
        if pass_no == 0 {
            stats.before = work.len()
        }
        stats.after = work.len();
        if work.is_empty() || pass_no == rounds {
            break;
        }
        work.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut pass = Pass::new(&m, &accept);
        let mut deleted = BTreeSet::new();
        let mut added = Vec::new();
        for (_, t) in work {
            if t.iter().any(|i| pass.busy.contains(i)) {
                continue;
            }
            if let Some(patch) = pass.best(t) {
                match patch.old.len() {
                    2 => stats.two_three += 1,
                    3 => stats.three_two += 1,
                    _ => stats.four_four += 1,
                }
                for i in patch.old {
                    deleted.insert(i);
                    pass.busy.extend(m.cells()[i])
                }
                added.extend(patch.new);
            }
        }
        if added.is_empty() {
            break;
        }
        let mut ts: Vec<_> = m
            .cells()
            .iter()
            .enumerate()
            .filter_map(|(i, &t)| (!deleted.contains(&i)).then_some(t))
            .collect();
        ts.extend(added);
        m = TetMesh::new(m.points().to_vec(), ts)?;
        stats.passes += 1;
    }
    if boundary(&m)? != boundary(mesh)?
        || (inspect(&m)?.total_measure - volume).abs() > 1e-9 * volume
    {
        return Err("flip validation failed");
    }
    Ok((m, stats))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn oriented(p: Vec<Point>, mut cells: Vec<Tet>) -> TetMesh {
        for c in &mut cells {
            if signed_measure(&coords(&p, *c)).unwrap() < 0. {
                c.swap(0, 1)
            }
        }
        TetMesh::new(p, cells).unwrap()
    }
    fn bipyramid(h: f64, three: bool) -> TetMesh {
        let p = vec![
            [1., 0., 0.],
            [-0.5, 0.866, 0.],
            [-0.5, -0.866, 0.],
            [0., 0., h],
            [0., 0., -h],
        ];
        oriented(
            p,
            if three {
                vec![[0, 1, 3, 4], [1, 2, 3, 4], [2, 0, 3, 4]]
            } else {
                vec![[0, 1, 2, 3], [0, 1, 2, 4]]
            },
        )
    }
    fn verify(m: TetMesh) -> FlipStats {
        let (v, r) = remove_slivers(&m, 1., 1, None).unwrap();
        assert_eq!(m.points(), v.points());
        assert_eq!(skin(m.cells()), skin(v.cells()));
        assert!(inspect(&v).unwrap().min_quality > inspect(&m).unwrap().min_quality);
        r
    }
    #[test]
    fn split_shared_face() {
        assert_eq!(verify(bipyramid(0.2, false)).two_three, 1)
    }
    #[test]
    fn remove_degree_three_edge() {
        assert_eq!(verify(bipyramid(2., true)).three_two, 1)
    }
    #[test]
    fn swap_octahedron_diagonal() {
        let m = oriented(
            vec![
                [1., 0., 0.],
                [0., 1., 0.],
                [-1., 0., 0.],
                [0., -1., 0.],
                [0., 0., 2.],
                [0., 0., -2.],
            ],
            vec![[0, 1, 4, 5], [1, 2, 4, 5], [2, 3, 4, 5], [3, 0, 4, 5]],
        );
        assert_eq!(verify(m).four_four, 1)
    }
    #[test]
    fn protect_volume_and_custom_constraints() {
        let m = bipyramid(2., true);
        let (same, s) = remove_slivers(&m, 1., 10, Some(0.65)).unwrap();
        assert_eq!(same, m);
        assert_eq!(s.passes, 0);
        assert_eq!(remove_slivers_with(&m, 1., 2, |_, _| false).unwrap().0, m);
        assert_eq!(remove_slivers(&m, 1., 0, None).unwrap().0, m);
        assert!(remove_slivers(&m, f64::NAN, 1, None).is_err());
    }
    #[test]
    fn concave_two_cell_patch_must_not_flip() {
        let m = oriented(
            vec![
                [0., 0., 0.],
                [1., 0., 0.],
                [0., 1., 0.],
                [2., 2., 0.01],
                [2., 2., -0.01],
            ],
            vec![[0, 1, 2, 3], [0, 1, 2, 4]],
        );
        assert_eq!(remove_slivers(&m, 1., 2, None).unwrap().0, m)
    }
}
