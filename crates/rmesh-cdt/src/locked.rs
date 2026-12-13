//! Transactional front search over closed triangular PLCs.
//! All accepted interior faces must be locally Delaunay.
use super::*;
use rmesh_predicates::{in_open_sphere, orientation_sign};
type Tet = [usize; 4];
fn faces([a, b, c, d]: Tet) -> [Triangle; 4] {
    [[a, b, c], [a, b, d], [a, c, d], [b, c, d]].map(key)
}
fn overlap(p: &[Point], a: Triangle, b: Triangle) -> bool {
    if a == b {
        return false;
    }
    if (0..3).any(|d| {
        a.iter().all(|&i| b.iter().all(|&j| p[i][d] < p[j][d]))
            || b.iter().all(|&j| a.iter().all(|&i| p[j][d] < p[i][d]))
    }) {
        return false;
    }
    cuts(p, a, b) || cuts(p, b, a)
}
fn free(p: &[Point], t: Tet) -> bool {
    for (i, &q) in p.iter().enumerate() {
        if t.contains(&i) {
            continue;
        }
        if (0..4).all(|j| {
            let mut v = t.map(|k| p[k]);
            v[j] = q;
            !orientation_sign(v[0], v[1], v[2], v[3]).is_lt()
        }) {
            return false;
        }
    }
    true
}
struct Search<'a> {
    s: &'a Surface,
    choices: BTreeMap<Triangle, Vec<Tet>>,
    states: usize,
    index: Tree,
    work: usize,
}
impl Search<'_> {
    fn candidates(&mut self, f: Triangle) -> Vec<Tet> {
        let p = &self.s.points;
        self.choices
            .entry(f)
            .or_insert_with(|| {
                let [a, b, c] = f;
                let mut out = vec![];
                for i in 0..p.len() {
                    if f.contains(&i) {
                        continue;
                    }
                    let mut t = [a, b, c, i];
                    let side = orientation_sign(p[a], p[b], p[c], p[i]);
                    if side.is_eq() {
                        continue;
                    }
                    if side.is_lt() {
                        t.swap(0, 1)
                    }
                    if !free(p, t) {
                        continue;
                    }
                    if faces(t)
                        .into_iter()
                        .any(|g| self.index.hits(p, g, bounds(p, g)))
                    {
                        continue;
                    }
                    out.push(t)
                }
                // Empty-sphere choices first; occluded sites are not a hard veto.
                out.sort_by_cached_key(|t| {
                    let [a, b, c, d] = t.map(|j| p[j]);
                    p.iter().filter(|&&q| in_open_sphere(a, b, c, d, q)).count()
                });
                out
            })
            .clone()
    }
    fn admissible(
        &self,
        t: Tet,
        front: &BTreeSet<Triangle>,
        used: &BTreeMap<Triangle, Tet>,
    ) -> bool {
        let p = &self.s.points;
        let triangles = faces(t);
        for &g in &triangles {
            if let Some(u) = used.get(&g) {
                if !front.contains(&g) {
                    return false;
                }
                let Some(&i) = t.iter().find(|v| !g.contains(v)) else {
                    return false;
                };
                let Some(&j) = u.iter().find(|v| !g.contains(v)) else {
                    return false;
                };
                let [x, y, z] = g.map(|k| p[k]);
                if orientation_sign(x, y, z, p[i]) == orientation_sign(x, y, z, p[j]) {
                    return false;
                }
                let [a, b, c, d] = u.map(|k| p[k]);
                if in_open_sphere(a, b, c, d, p[i]) {
                    return false;
                }
            }
        }
        for &g in &triangles {
            if !used.contains_key(&g) && used.keys().any(|&h| overlap(p, g, h)) {
                return false;
            }
        }

        true
    }
    // Roll back only modified faces. No recursion or cloned fronts.
    fn search(&mut self) -> Result<Vec<Tet>> {
        struct Frame {
            options: Vec<Tet>,
            undo: Option<(Tet, Vec<Triangle>)>,
        }
        let mut front: BTreeSet<_> = self.s.faces.keys().copied().collect();
        let mut used = BTreeMap::new();
        let mut cells = Vec::new();
        let mut stack = Vec::<Frame>::new();
        let mut descend = true;
        loop {
            if descend {
                if front.is_empty() {
                    return Ok(cells);
                }
                self.states = self
                    .states
                    .checked_sub(1)
                    .ok_or("front search exhausted state budget")?;
                let f = *front
                    .iter()
                    .find(|t| used.contains_key(*t))
                    .or_else(|| front.first())
                    .ok_or("missing front")?;
                // Bound cumulative candidate enumeration, not patch cardinality.
                if !self.choices.contains_key(&f) {
                    self.work = self
                        .work
                        .checked_sub(self.s.points.len().saturating_pow(2))
                        .ok_or("front candidate work exhausted")?;
                }
                let mut options = self.candidates(f);
                options.reverse();
                stack.push(Frame {
                    options,
                    undo: None,
                });
            }
            let frame = stack.last_mut().ok_or("no admissible fixed front")?;
            if let Some((t, new)) = frame.undo.take() {
                for g in faces(t) {
                    if !front.remove(&g) {
                        front.insert(g);
                    }
                }
                for g in new {
                    used.remove(&g);
                }
                cells.pop();
            }
            let Some(t) = frame.options.pop() else {
                stack.pop();
                descend = false;
                continue;
            };
            descend = false;
            if !self.admissible(t, &front, &used) {
                continue;
            }
            if cells.is_empty()
                && !inside(
                    self.s,
                    rmesh_geometry::centroid(&t.map(|i| self.s.points[i])).ok_or("bad centroid")?,
                )?
            {
                continue;
            }
            let mut fresh = vec![];
            for g in faces(t) {
                if !front.remove(&g) {
                    front.insert(g);
                }
                if let std::collections::btree_map::Entry::Vacant(e) = used.entry(g) {
                    e.insert(t);
                    fresh.push(g)
                }
            }
            frame.undo = Some((t, fresh));
            cells.push(t);
            descend = true;
        }
    }
}
fn wrap(s: &Surface) -> Result<Volume> {
    let mut run = Search {
        s,
        choices: BTreeMap::new(),
        index: Tree::new(&s.points, s.faces.keys().copied().collect()),
        work: 128_000_000,
        states: 4096.max(s.faces.len().saturating_mul(8)),
    };
    let cells = run.search()?;
    finish(s, cells)
}
fn finish(s: &Surface, cells: Vec<Tet>) -> Result<Volume> {
    if cells.iter().flatten().collect::<BTreeSet<_>>().len() != s.points.len() {
        return Err("unused vertex in fixed-face solution");
    }
    let mesh = TetMesh::new(s.points.clone(), cells)?;
    let all = facets(&mesh)?;
    for face in &all {
        if let Some(j) = face.neighbour {
            let other = mesh.cells()[j]
                .iter()
                .find(|v| !face.nodes.contains(v))
                .ok_or("no opposite vertex")?;
            let [a, b, c, d] = mesh.vertices(&mesh.cells()[face.owner]);
            if in_open_sphere(a, b, c, d, mesh.points()[*other]) {
                return Err("non-Delaunay internal face after stitching");
            }
        }
    }
    let exterior = all
        .iter()
        .filter(|f| f.neighbour.is_none())
        .map(face_key)
        .collect::<Result<BTreeSet<_>>>()?;
    if !exterior.iter().eq(s.faces.keys()) {
        return Err("incomplete locked boundary");
    }
    Ok(Volume {
        mesh,
        markers: s.faces.clone(),
        stats: Stats::default(),
    })
}

// A ray through a vertex or edge has ambiguous parity. Discard that ray
// rather than using an epsilon to nudge the PLC or double-count hits.
pub(super) fn inside(s: &Surface, q: Point) -> Result<bool> {
    let scale = s
        .points
        .iter()
        .map(|&p| distance2(q, p))
        .fold(0., f64::max)
        .sqrt()
        * 2.;
    'rays: for k in 1..=32 {
        let t = k as f64 / 33.;
        let dir = [1., t, t * t];
        let r = std::array::from_fn(|i| q[i] + scale * dir[i]);
        let mut hits = 0;
        for &f in s.faces.keys() {
            let [a, b, c] = f.map(|i| s.points[i]);
            let u = orientation_sign(a, b, c, q);
            let v = orientation_sign(a, b, c, r);
            if u == v && !u.is_eq() {
                continue;
            }
            if u.is_eq() && v.is_eq() {
                continue 'rays;
            }
            let side = [
                orientation_sign(q, r, a, b),
                orientation_sign(q, r, b, c),
                orientation_sign(q, r, c, a),
            ];
            if side.iter().any(|x| x.is_gt()) && side.iter().any(|x| x.is_lt()) {
                continue;
            }
            if u.is_eq() {
                return Err("candidate lies on the surface");
            }
            if side.iter().any(|x| x.is_eq()) {
                continue 'rays;
            }
            hits += 1;
        }
        return Ok(hits % 2 == 1);
    }
    Err("ambiguous shell classification")
}
fn seeded(s: &Surface, budget: usize) -> Result<Volume> {
    if let Ok(v) = wrap(s) {
        return Ok(v);
    }
    if budget == 0 {
        return Err("no solution in fixed-face search");
    }
    // Intersections of coordinate slabs give candidate interior points
    // away from the planes of axis-aligned features, including concave corners.
    let axes: [Vec<f64>; 3] = std::array::from_fn(|i| {
        let mut x: Vec<_> = s.points.iter().map(|p| p[i]).collect();
        x.sort_by(f64::total_cmp);
        x.dedup();
        let mut gaps: Vec<_> = x
            .windows(2)
            .map(|a| (a[1] - a[0], (a[0] + a[1]) * 0.5))
            .collect();
        gaps.sort_by(|a, b| b.0.total_cmp(&a.0));
        gaps.into_iter().take(3).map(|a| a.1).collect()
    });
    let mut choices = Vec::new();
    for &x in &axes[0] {
        for &y in &axes[1] {
            for &z in &axes[2] {
                let q = [x, y, z];
                if check_points(&[q], false).is_ok()
                    && !s.points.contains(&q)
                    && inside(s, q) == Ok(true)
                {
                    choices.push(q)
                }
            }
        }
    }
    let mut augmented = s.clone();
    for q in choices.into_iter().take(8) {
        augmented.points.push(q);
        if let Ok(mut v) = wrap(&augmented) {
            v.stats.adaptive = 1;
            return Ok(v);
        }
        augmented.points.pop();
    }
    Err("no fixed-face solution within search limits")
}
/// Retain unaffected Delaunay cells, then solve only the components of the
/// residual front. Each component must be a closed manifold before we use it.
fn local_recovery(s: &Surface, budget: usize, expand: usize) -> Result<Volume> {
    let dt = rmesh_delaunay::tetrahedralize(s.points.clone())?;
    let mut cut = BTreeSet::new();
    let fs = facets(&dt)?;
    let actual: BTreeSet<_> = fs.iter().map(face_key).collect::<Result<_>>()?;
    let missing: Vec<_> = s
        .faces
        .keys()
        .filter(|f| !actual.contains(*f))
        .copied()
        .collect();
    let index = Tree::new(&s.points, missing);
    let mut adj = vec![vec![]; dt.cells().len()];
    for f in fs {
        let k = face_key(&f)?;
        if s.faces.contains_key(&k) {
            continue;
        }
        if index.hits(&s.points, k, bounds(&s.points, k)) {
            cut.insert(f.owner);
            if let Some(j) = f.neighbour {
                cut.insert(j);
            }
        } else if let Some(j) = f.neighbour {
            adj[j].push(f.owner);
            adj[f.owner].push(j)
        }
    }
    for _ in 0..expand {
        let new: BTreeSet<_> = cut.iter().flat_map(|&id| adj[id].iter().copied()).collect();
        cut.extend(new);
    }
    let mut remaining: BTreeSet<_> = s.faces.keys().copied().collect();
    let mut cells = vec![];
    let mut visited = cut;
    for (i, t) in dt.cells().iter().enumerate() {
        if !visited.insert(i) {
            continue;
        }
        let keep = inside(
            s,
            rmesh_geometry::centroid(&dt.vertices(t)).ok_or("no centroid")?,
        )?;
        let mut stack = vec![i];
        while let Some(j) = stack.pop() {
            if keep {
                let c = dt.cells()[j];
                cells.push(c);
                for f in faces(c) {
                    if !remaining.remove(&f) {
                        remaining.insert(f);
                    }
                }
            }
            for &other in &adj[j] {
                if visited.insert(other) {
                    stack.push(other)
                }
            }
        }
    }
    if remaining.is_empty() {
        return finish(s, cells);
    }
    // Connected patches are keyed by shared edges. Never fill a nested
    // shell independently: the global parity test below rejects that case.
    let mut incident = BTreeMap::<Edge, Vec<Triangle>>::new();
    for &f in &remaining {
        for e in edges(f) {
            incident.entry(e).or_default().push(f)
        }
    }
    let mut augmented = s.clone();
    let retained = cells.len();
    while let Some(first) = remaining.pop_first() {
        let mut stack = vec![first];
        let mut local = BTreeMap::new();
        let mut ids = vec![];
        let mut tris = vec![];
        while let Some(f) = stack.pop() {
            let t = f.map(|v| {
                *local.entry(v).or_insert_with(|| {
                    ids.push(v);
                    ids.len() - 1
                })
            });
            tris.push((t, 1u32));
            for e in edges(f) {
                for &adj in &incident[&e] {
                    if remaining.remove(&adj) {
                        stack.push(adj)
                    }
                }
            }
        }
        let patch = Surface::new(ids.iter().map(|&i| s.points[i]).collect(), tris)?;
        let v = boundary_cone(&patch)
            .or_else(|_| seeded(&patch, budget - (augmented.points.len() - s.points.len())))?;
        for &q in &v.mesh.points()[ids.len()..] {
            ids.push(augmented.points.len());
            augmented.points.push(q)
        }
        for t in v.mesh.cells() {
            if !inside(
                s,
                rmesh_geometry::centroid(&v.mesh.vertices(t)).ok_or("empty cell")?,
            )? {
                return Err("patch would fill exterior");
            }
            cells.push(t.map(|i| ids[i]))
        }
    }
    // A retained island cannot be swallowed by a local patch, even if
    // its centroid happens to be classified as material.
    for (j, t) in cells.iter().enumerate().skip(retained) {
        if !free(&augmented.points, *t) {
            return Err("replacement encloses another vertex");
        }
        for &other in &cells[..j] {
            if (0..3).any(|d| {
                t.iter().all(|&a| {
                    other
                        .iter()
                        .all(|&b| augmented.points[a][d] < augmented.points[b][d])
                }) || t.iter().all(|&a| {
                    other
                        .iter()
                        .all(|&b| augmented.points[a][d] > augmented.points[b][d])
                })
            }) {
                continue;
            }
            for f in faces(*t) {
                if faces(other)
                    .into_iter()
                    .any(|g| overlap(&augmented.points, f, g))
                {
                    return Err("intersecting patch after stitching");
                }
            }
        }
    }
    let mut v = finish(&augmented, cells)?;
    v.stats.adaptive = augmented.points.len() - s.points.len();
    Ok(v)
}
// A separating coordinate plane certifies that the two sides cannot
// contain one another. Nested shells must stay together for parity carving.
fn groups(s: &Surface) -> Vec<Vec<Triangle>> {
    let mut result = vec![];
    let mut stack = vec![s.faces.keys().copied().collect::<Vec<_>>()];
    while let Some(mut faces) = stack.pop() {
        let mut parts = vec![];
        for axis in 0..3 {
            let interval = |f: &Triangle| {
                let v = f.map(|i| s.points[i][axis]);
                (
                    v.into_iter().fold(f64::INFINITY, f64::min),
                    v.into_iter().fold(f64::NEG_INFINITY, f64::max),
                )
            };
            faces.sort_by(|a, b| interval(a).0.total_cmp(&interval(b).0));
            let mut high = f64::NEG_INFINITY;
            let mut start = 0;
            for (j, t) in faces.iter().enumerate() {
                let (lo, hi) = interval(t);
                if j > 0 && lo > high {
                    parts.push(faces[start..j].to_vec());
                    start = j
                }
                high = high.max(hi)
            }
            if !parts.is_empty() {
                parts.push(faces[start..].to_vec());
                break;
            }
        }
        if parts.is_empty() {
            result.push(faces)
        } else {
            stack.extend(parts)
        }
    }
    result
}
pub(super) fn solve(s: &Surface, budget: usize) -> Result<Volume> {
    let pieces = groups(s);
    if pieces.len() > 1 {
        let mut all = s.clone();
        let mut cells = Vec::new();
        let mut left = budget;
        for tris in pieces {
            let mut ids = Vec::new();
            let mut local = BTreeMap::new();
            let mut part = Surface {
                points: Vec::new(),
                faces: Markers::new(),
            };
            for t in tris {
                let f = t.map(|j| {
                    *local.entry(j).or_insert_with(|| {
                        ids.push(j);
                        part.points.push(s.points[j]);
                        ids.len() - 1
                    })
                });
                part.faces.insert(key(f), s.faces[&t]);
            }
            let v = part.preserve_facets(left)?;
            let n = ids.len();
            for &q in &v.mesh.points()[n..] {
                left = left
                    .checked_sub(1)
                    .ok_or("fixed-face interior budget exhausted")?;
                ids.push(all.points.len());
                all.points.push(q)
            }
            cells.extend(v.mesh.cells().iter().map(|t| t.map(|j| ids[j])));
        }
        let mut v = finish(&all, cells)?;
        v.stats.adaptive = budget - left;
        return Ok(v);
    }
    if let Ok(v) = boundary_cone(s) {
        return Ok(v);
    }
    if s.faces.len() <= 48 {
        return seeded(s, budget);
    }
    let mut err = "no local cavity";
    for expansion in 0..=2 {
        match local_recovery(s, budget, expansion) {
            Ok(v) => return Ok(v),
            Err(e) => err = e,
        }
    }
    if s.faces.len().saturating_mul(s.points.len()) <= 200_000 {
        return seeded(s, budget);
    }
    Err(err)
}

// Hierarchy over missing facets. Closed boxes keep touching and coplanar cases.
type Box3 = [Point; 2];
fn bounds(p: &[Point], t: Triangle) -> Box3 {
    let [a, b, c] = t.map(|i| p[i]);
    [
        std::array::from_fn(|i| a[i].min(b[i]).min(c[i])),
        std::array::from_fn(|i| a[i].max(b[i]).max(c[i])),
    ]
}
struct Tree {
    bbox: Box3,
    leaf: Vec<Triangle>,
    branches: Option<Box<[Tree; 2]>>,
}
impl Tree {
    fn new(p: &[Point], mut leaf: Vec<Triangle>) -> Self {
        let mut bbox = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        for &t in &leaf {
            let [lo, hi] = bounds(p, t);
            for k in 0..3 {
                bbox[0][k] = bbox[0][k].min(lo[k]);
                bbox[1][k] = bbox[1][k].max(hi[k]);
            }
        }
        let mut branches = None;
        if leaf.len() > 8 {
            let width = |k: usize| bbox[1][k] - bbox[0][k];
            let axis = (0..3)
                .max_by(|&a, &b| width(a).total_cmp(&width(b)))
                .unwrap_or(0);
            let mid = leaf.len() / 2;
            let center = |t: Triangle| t.map(|i| p[i][axis]).iter().sum::<f64>();
            leaf.select_nth_unstable_by(mid, |&a, &b| center(a).total_cmp(&center(b)));
            let right = leaf.split_off(mid);
            branches = Some(Box::new([
                Self::new(p, std::mem::take(&mut leaf)),
                Self::new(p, right),
            ]));
        }
        Self {
            bbox,
            leaf,
            branches,
        }
    }
    fn hits(&self, p: &[Point], f: Triangle, b: Box3) -> bool {
        if (0..3).any(|i| self.bbox[0][i] > b[1][i] || self.bbox[1][i] < b[0][i]) {
            return false;
        }
        match &self.branches {
            Some(nodes) => nodes.iter().any(|n| n.hits(p, f, b)),
            None => self.leaf.iter().any(|&g| overlap(p, g, f)),
        }
    }
}

// Try high-valence existing corners as apices. The opposite triangles
// must strictly face the apex. A connected link and the exact exterior
// audit exclude missing wedges, internal walls and unfilled cavities.
fn boundary_cone(s: &Surface) -> Result<Volume> {
    let mut valence = vec![0usize; s.points.len()];
    for f in s.faces.keys() {
        for &i in f {
            valence[i] += 1
        }
    }
    let mut order: Vec<_> = (0..valence.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(valence[i]));
    'candidates: for apex in order.into_iter().take(12) {
        let mut cells = vec![];
        let mut rim = BTreeMap::<usize, Vec<usize>>::new();
        for &[a, b, c] in s.faces.keys() {
            let f = [a, b, c];
            if f.contains(&apex) {
                let Some([x, y]) = edges(f).into_iter().find(|e| !e.contains(&apex)) else {
                    continue 'candidates;
                };
                rim.entry(x).or_default().push(y);
                rim.entry(y).or_default().push(x);
                continue;
            }
            let [x, y, z] = f.map(|i| s.points[i]);
            let side = orientation_sign(x, y, z, s.points[apex]);
            if side.is_eq() {
                continue 'candidates;
            }
            cells.push(if side.is_gt() {
                [a, b, c, apex]
            } else {
                [a, c, b, apex]
            });
        }
        let Some(&start) = rim.keys().next() else {
            continue;
        };
        let mut seen = BTreeSet::new();
        let mut todo = vec![start];
        while let Some(i) = todo.pop() {
            if seen.insert(i) {
                todo.extend(&rim[&i])
            }
        }
        if seen.len() != rim.len() {
            continue;
        }
        if let Ok(v) = finish(s, cells) {
            return Ok(v);
        }
    }
    Err("no visible boundary apex")
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn front_without_fast_paths() {
        let mut p = vec![];
        for x in -65i32..=65 {
            for y in -65i32..=65 {
                if x * x + y * y == 65 * 65 {
                    p.push([x as f64, y as f64, 0.]);
                }
            }
        }
        p.sort_by(|a, b| a[1].atan2(a[0]).total_cmp(&b[1].atan2(b[0])));
        let n = p.len();
        assert!(n > 24);
        p.push([0., 0., 60.]);
        let tris = (0..n)
            .map(|i| ([i, (i + 1) % n, n], 1))
            .chain((1..n - 1).map(|i| ([0, i, i + 1], 2)));
        let s = Surface::new(p, tris).unwrap();
        let v = wrap(&s).unwrap();
        assert_eq!(v.mesh.cells().len(), n - 2);
        assert_eq!(v.markers, s.faces);
    }
}
