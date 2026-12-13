//! Steiner recovery on a full Delaunay triangulation, followed by parity carving.
use rmesh_core::{Point, Result, TetMesh, check_points};
use rmesh_delaunay::{insert_point, tetrahedralize};
use rmesh_geometry::distance2;
use rmesh_predicates::{orient2d, orient3d};
use rmesh_topology::{Face, facets};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
pub type Triangle = [usize; 3];
pub type Edge = [usize; 2];
pub type Markers = BTreeMap<Triangle, u32>;
#[derive(Debug, Clone)]
pub struct Surface {
    points: Vec<Point>,
    faces: Markers,
}
#[derive(Debug, Default, Clone, Copy)]
pub struct Stats {
    pub edge_splits: usize,
    pub face_splits: usize,
    pub adaptive: usize,
}
impl Stats {
    pub fn added(&self) -> usize {
        self.edge_splits + self.face_splits + self.adaptive
    }
}
#[derive(Debug)]
pub struct Volume {
    pub mesh: TetMesh,
    pub markers: Markers,
    pub stats: Stats,
}
#[derive(Debug, Clone, Copy)]
pub enum Site {
    Midpoint(Edge),
    Interior(Point),
}
fn key<const N: usize>(mut v: [usize; N]) -> [usize; N] {
    v.sort_unstable();
    v
}
fn edges([a, b, c]: Triangle) -> [Edge; 3] {
    [[a, b], [a, c], [b, c]]
}
fn projected(p: Point, i: usize) -> Point {
    [p[i], p[(i + 1) % 3], 0.]
}
impl Surface {
    /// Each undirected edge must have two incident triangles. Winding is inferred.
    pub fn new(
        points: Vec<Point>,
        triangles: impl IntoIterator<Item = (Triangle, u32)>,
    ) -> Result<Self> {
        check_points(&points, false)?;
        let mut faces = Markers::new();
        let mut links = vec![BTreeMap::<usize, Vec<usize>>::new(); points.len()];
        for (v, tag) in triangles {
            let t = key(v);
            if tag == 0
                || tag > i32::MAX as u32
                || t[2] >= points.len()
                || faces.insert(t, tag).is_some()
            {
                return Err("invalid index, duplicate facet or invalid surface marker");
            }
            let [a, b, c] = t.map(|i| points[i]);
            if (0..3).all(|i| orient2d(projected(a, i), projected(b, i), projected(c, i)) == 0.) {
                return Err("degenerate surface triangle");
            }
            for i in 0..3 {
                let (a, b, c) = (t[i], t[(i + 1) % 3], t[(i + 2) % 3]);
                links[a].entry(b).or_default().push(c);
                links[a].entry(c).or_default().push(b);
            }
        }
        // Every vertex link must be a single cycle, including on inner shells.
        for link in links {
            let mut stack = vec![*link.keys().next().ok_or("unused surface vertex")?];
            let mut seen = BTreeSet::new();
            while let Some(v) = stack.pop() {
                if !seen.insert(v) {
                    continue;
                }
                if link[&v].len() != 2 {
                    return Err("surface is open or has a nonmanifold edge");
                }
                stack.extend(link[&v].iter().copied());
            }
            if seen.len() != link.len() {
                return Err("nonmanifold vertex link");
            }
        }
        if faces.is_empty() {
            return Err("empty surface");
        }
        validate_intersections(&points, &faces)?;
        Ok(Self { points, faces })
    }
    pub fn points(&self) -> &[Point] {
        &self.points
    }
    pub fn markers(&self) -> &Markers {
        &self.faces
    }
    pub fn generate(&self, budget: usize) -> Result<Volume> {
        self.generate_with(budget, |_| Ok(None))
    }
    /// Recheck all constraints after each insertion. The callback receives only interior cells.
    pub fn generate_with(
        &self,
        budget: usize,
        mut choose: impl FnMut(&TetMesh) -> Result<Option<Site>>,
    ) -> Result<Volume> {
        let mut full = tetrahedralize(self.points.clone())?;
        let mut marks = self.faces.clone();
        let mut stats = Stats::default();
        loop {
            let faces = facets(&full)?;
            let repair = missing(&full, &faces, &marks)?;
            let site = if let Some(s) = repair {
                if stats.added() >= budget {
                    return Err("boundary recovery exhausted Steiner budget");
                }
                s
            } else {
                let mesh = carve(&full, &faces, &marks)?;
                let Some(s) = choose(&mesh)? else {
                    let initial = patch_areas(&self.points, &self.faces);
                    let final_areas = patch_areas(mesh.points(), &marks);
                    if initial.iter().any(|(id, a)| {
                        !final_areas
                            .get(id)
                            .is_some_and(|b| (a - b).abs() <= 1e-9 * a)
                    }) {
                        return Err("boundary patch area changed during recovery");
                    }
                    return Ok(Volume {
                        mesh,
                        markers: marks,
                        stats,
                    });
                };
                if stats.added() >= budget {
                    return Err("adaptive refinement exhausted Steiner budget");
                }
                stats.adaptive += 1;
                match s {
                    Site::Midpoint([a, b]) => {
                        if a == b
                            || !mesh
                                .cells()
                                .iter()
                                .any(|c| c.contains(&a) && c.contains(&b))
                        {
                            return Err("expected an interior mesh edge");
                        }
                        Repair::Edge(key([a, b]))
                    }
                    Site::Interior(q) => {
                        check_points(&[q], false)?;
                        if !mesh
                            .cells()
                            .iter()
                            .any(|c| strict_inside(mesh.vertices(c), q))
                        {
                            return Err("refinement point must be strictly inside a cell");
                        }
                        full = insert_point(&full, q)?;
                        continue;
                    }
                }
            };
            let n = full.points().len();
            let p = full.points();
            let q = match site {
                Repair::Edge([a, b]) => {
                    if b >= n || a == b {
                        return Err("invalid split edge");
                    }
                    if repair.is_some() {
                        stats.edge_splits += 1
                    }
                    let touched: Vec<_> = marks
                        .keys()
                        .filter(|t| t.contains(&a) && t.contains(&b))
                        .copied()
                        .collect();
                    for t in touched {
                        let tag = marks.remove(&t).ok_or("missing segment")?;
                        let c = t
                            .into_iter()
                            .find(|&i| i != a && i != b)
                            .ok_or("collapsed segment")?;
                        marks.insert(key([a, n, c]), tag);
                        marks.insert(key([n, b, c]), tag);
                    }
                    std::array::from_fn(|i| (p[a][i] + p[b][i]) * 0.5)
                }
                Repair::Face(t) => {
                    stats.face_splits += 1;
                    let tag = marks.remove(&t).ok_or("missing facet")?;
                    for [a, b] in edges(t) {
                        marks.insert([a, b, n], tag);
                    }
                    let [a, b, c] = t.map(|i| p[i]);
                    std::array::from_fn(|i| 0.5 * a[i] + 0.25 * b[i] + 0.25 * c[i])
                }
            };
            if p.contains(&q) {
                return Err("recovery stalled at an existing point");
            }
            full = insert_point(&full, q)?;
        }
    }
}
pub fn strict_inside(t: [Point; 4], q: Point) -> bool {
    (0..4).all(|i| {
        let mut v = t;
        v[i] = q;
        orient3d(v[0], v[1], v[2], v[3]) > 0.
    })
}
#[derive(Clone, Copy)]
enum Repair {
    Edge(Edge),
    Face(Triangle),
}
fn face_key(f: &Face) -> Result<Triangle> {
    Ok(key(f
        .nodes
        .as_slice()
        .try_into()
        .map_err(|_| "expected tri face")?))
}
fn missing(m: &TetMesh, faces: &[Face], marks: &Markers) -> Result<Option<Repair>> {
    let mut tris = BTreeSet::new();
    let mut segments = BTreeSet::new();
    for f in faces {
        let t = face_key(f)?;
        tris.insert(t);
        segments.extend(edges(t));
    }
    let mut candidate = None;
    let mut longest = 0.;
    for &t in marks.keys() {
        if tris.contains(&t) {
            continue;
        }
        if candidate.is_none() {
            candidate = Some(Repair::Face(t))
        }
        for e in edges(t) {
            if !segments.contains(&e) {
                let d = distance2(m.points()[e[0]], m.points()[e[1]]);
                if d > longest {
                    longest = d;
                    candidate = Some(Repair::Edge(e))
                }
            }
        }
    }
    Ok(candidate)
}
fn carve(m: &TetMesh, faces: &[Face], marks: &Markers) -> Result<TetMesh> {
    // A virtual outside cell connects every convex hull face. Crossing a shell flips parity.
    let outside = m.cells().len();
    let mut graph = vec![vec![]; outside + 1];
    for f in faces {
        let (a, b) = (f.owner, f.neighbour.unwrap_or(outside));
        let flip = marks.contains_key(&face_key(f)?);
        graph[a].push((b, flip));
        graph[b].push((a, flip));
    }
    let mut state = vec![None; graph.len()];
    state[outside] = Some(false);
    let mut queue = VecDeque::from([(outside, false)]);
    while let Some((i, s)) = queue.pop_front() {
        for &(j, flip) in &graph[i] {
            let next = s ^ flip;
            match state[j] {
                None => {
                    state[j] = Some(next);
                    queue.push_back((j, next))
                }
                Some(x) if x != next => return Err("inconsistent boundary parity"),
                _ => {}
            }
        }
    }
    let mut used = vec![false; m.points().len()];
    let mut cells = Vec::new();
    for (i, &c) in m.cells().iter().enumerate() {
        if state[i].ok_or("unreachable cell")? {
            cells.push(c);
            for j in c {
                used[j] = true
            }
        }
    }
    if used.contains(&false) {
        return Err("unused vertex after domain extraction");
    }
    let mesh = TetMesh::new(m.points().to_vec(), cells)?;
    let boundary: BTreeSet<_> = facets(&mesh)?
        .iter()
        .filter(|f| f.neighbour.is_none())
        .map(face_key)
        .collect::<Result<_>>()?;
    if !boundary.iter().eq(marks.keys()) {
        return Err("boundary coverage mismatch");
    }
    Ok(mesh)
}

fn same_side(s: [f64; 3]) -> bool {
    s.iter().all(|&v| v >= 0.) || s.iter().all(|&v| v <= 0.)
}
fn cuts(p: &[Point], a: Triangle, b: Triangle) -> bool {
    let [x, y, z] = b.map(|j| p[j]);
    let plane = |q| orient3d(x, y, z, q);
    let axis = (0..3)
        .find(|&i| orient2d(projected(x, i), projected(y, i), projected(z, i)) != 0.)
        .unwrap_or(0);
    let proj = |v| projected(v, axis);
    let [l, m, n] = [x, y, z].map(proj);
    for i in a {
        if !b.contains(&i) && plane(p[i]) == 0. {
            let q = proj(p[i]);
            if same_side([orient2d(l, m, q), orient2d(m, n, q), orient2d(n, l, q)]) {
                return true;
            }
        }
    }
    for [i, j] in edges(a) {
        let (s, t) = (p[i], p[j]);
        let (u, v) = (plane(s), plane(t));
        if (u > 0. && v < 0.) || (u < 0. && v > 0.) {
            if same_side([
                orient3d(s, t, x, y),
                orient3d(s, t, y, z),
                orient3d(s, t, z, x),
            ]) {
                return true;
            }
        } else if u == 0. && v == 0. {
            let (s, t) = (proj(s), proj(t));
            for (c, d) in [(l, m), (m, n), (n, l)] {
                if orient2d(s, t, c) * orient2d(s, t, d) < 0.
                    && orient2d(c, d, s) * orient2d(c, d, t) < 0.
                {
                    return true;
                }
            }
        }
    }
    false
}
fn validate_intersections(p: &[Point], marks: &Markers) -> Result<()> {
    let mut boxes: Vec<_> = marks
        .keys()
        .map(|&t| {
            let lo: Point =
                std::array::from_fn(|i| t.iter().map(|&j| p[j][i]).fold(f64::INFINITY, f64::min));
            let hi: Point = std::array::from_fn(|i| {
                t.iter().map(|&j| p[j][i]).fold(f64::NEG_INFINITY, f64::max)
            });
            (lo, hi, t)
        })
        .collect();
    boxes.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
    for (k, &(lo, hi, a)) in boxes.iter().enumerate() {
        for &(l, h, b) in &boxes[k + 1..] {
            if l[0] > hi[0] {
                break;
            }
            if (1..3).any(|i| l[i] > hi[i] || h[i] < lo[i]) {
                continue;
            }
            if cuts(p, a, b) || cuts(p, b, a) {
                return Err("intersecting or overlapping surface triangles");
            }
        }
    }
    Ok(())
}

fn patch_areas(p: &[Point], faces: &Markers) -> BTreeMap<u32, f64> {
    let mut areas = BTreeMap::new();
    for (&t, &tag) in faces {
        let [a, b, c] = t.map(|i| p[i]);
        let normal: Point =
            std::array::from_fn(|i| orient2d(projected(a, i), projected(b, i), projected(c, i)));
        *areas.entry(tag).or_default() += 0.5 * distance2(normal, [0.; 3]).sqrt();
    }
    areas
}
