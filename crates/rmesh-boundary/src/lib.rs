//! Graded layers above a flat XY mesh or a connected oriented triangle patch.
use rmesh_core::Result;
use rmesh_hybrid::HybridMesh;
pub fn graded(base: &HybridMesh, first: f64, growth: f64, count: usize) -> Result<HybridMesh> {
    if !(1..=100000).contains(&count)
        || !growth.is_finite()
        || growth <= 0.
        || !first.is_finite()
        || first <= 0.
    {
        return Err("invalid layer parameters");
    }
    let mut z = vec![0.];
    let mut h = first;
    let mut height = 0.;
    for _ in 0..count {
        height += h;
        z.push(height);
        h *= growth
    }
    rmesh_extrude::layers(base, &z)
}

/// Extrude a closed connected triangular wall by vertex normals. Negative
/// thickness grows inward. Reject collisions and folded layers.
pub fn normal_layers(
    s: &rmesh_cdt::volume::Surface,
    first: f64,
    growth: f64,
    layers: usize,
) -> Result<HybridMesh> {
    normal_patch(
        s.points(),
        s.markers().keys().copied().collect(),
        first,
        growth,
        layers,
    )
}
/// Closed walls are oriented outward. An open patch uses its first
/// triangle as the orientation seed. The sign selects the side.
pub fn normal_patch(
    p: &[rmesh_core::Point],
    tris: Vec<[usize; 3]>,
    first: f64,
    growth: f64,
    layers: usize,
) -> Result<HybridMesh> {
    Ok(build(p, tris, first, growth, layers, None, None)?.mesh)
}
pub struct FittedLayers {
    pub mesh: HybridMesh,
    /// Fraction of the requested total height retained by each column.
    pub fractions: Vec<f64>,
}
/// Fit a connected wall while keeping every column's original layer count
/// and ratio. No column may be shorter than minimum * requested height.
pub fn fit_patch(
    p: &[rmesh_core::Point],
    tris: Vec<[usize; 3]>,
    first: f64,
    growth: f64,
    layers: usize,
    minimum: f64,
) -> Result<FittedLayers> {
    if !(0. < minimum && minimum <= 1.) {
        return Err("expected minimum retained thickness fraction in (0,1]");
    }
    build(p, tris, first, growth, layers, Some(minimum), None)
}
fn build(
    p: &[rmesh_core::Point],
    mut tris: Vec<[usize; 3]>,
    first: f64,
    growth: f64,
    layers: usize,
    minimum: Option<f64>,
    obstacle: Option<&rmesh_cdt::volume::Surface>,
) -> Result<FittedLayers> {
    use rmesh_core::{Cell, Point};
    use rmesh_geometry::{area_vector, distance2, sub};
    use std::collections::BTreeMap;
    if !first.is_finite()
        || first == 0.
        || !growth.is_finite()
        || growth <= 0.
        || layers == 0
        || layers.saturating_mul(tris.len()) > 500000
    {
        return Err("bad layer settings or too many cells");
    }
    rmesh_core::check_points(p, false)?;
    if tris.is_empty() || tris.iter().flatten().any(|&j| j >= p.len()) {
        return Err("bad patch");
    }
    let n = p.len();

    let mut uses = BTreeMap::<[usize; 2], Vec<(usize, bool)>>::new();
    for (i, t) in tris.iter().enumerate() {
        for j in 0..3 {
            let (a, b) = (t[j], t[(j + 1) % 3]);
            uses.entry([a.min(b), a.max(b)])
                .or_default()
                .push((i, a < b))
        }
    }
    let mut graph = vec![vec![]; tris.len()];
    let mut rim = Vec::new();
    for (&edge, pair) in &uses {
        if pair.len() == 1 {
            rim.push(edge);
            continue;
        }
        let &[(a, u), (b, v)] = pair.as_slice() else {
            return Err("nonmanifold wall");
        };
        graph[a].push((b, u == v));
        graph[b].push((a, u == v))
    }
    let mut flip = vec![None; tris.len()];
    flip[0] = Some(false);
    let mut stack = vec![(0, false)];
    while let Some((i, f)) = stack.pop() {
        for &(j, r) in &graph[i] {
            let v = f ^ r;
            match flip[j] {
                Some(old) if old != v => return Err("nonorientable wall"),
                None => {
                    flip[j] = Some(v);
                    stack.push((j, v))
                }
                _ => {}
            }
        }
    }
    for (t, f) in tris.iter_mut().zip(flip) {
        if f.ok_or("expected one connected wall")? {
            t.swap(1, 2)
        }
    }
    let mut normals = vec![[0.; 3]; n];
    let mut vol = 0.;
    for &t in &tris {
        let a = area_vector(&t.map(|i| p[i])).ok_or("bad face")?;
        let delta = sub(p[t[0]], p[0]);
        vol += (0..3).map(|j| a[j] * delta[j]).sum::<f64>();
        for k in t {
            for (v, x) in normals[k].iter_mut().zip(a) {
                *v += x
            }
        }
    }
    if rim.is_empty() && vol == 0. {
        return Err("zero-volume wall");
    }
    let sign = if rim.is_empty() {
        vol.signum() * first.signum()
    } else {
        first.signum()
    };
    if sign < 0. {
        for t in &mut tris {
            t.swap(1, 2)
        }
    }
    for a in &mut normals {
        let len = distance2(*a, [0.; 3]).sqrt();
        if len == 0. {
            return Err("undefined vertex normal");
        }
        *a = a.map(|x| sign * x / len)
    }
    let mut total = 0.;
    let mut step = first.abs();
    for _ in 0..layers {
        total += step;
        step *= growth
    }
    if !total.is_finite() {
        return Err("non-finite layer height");
    }
    let attempt = |fractions: &[f64]| -> Result<HybridMesh> {
        let mut points = p.to_vec();
        let mut cells = Vec::new();
        let mut height = 0.;
        let mut h = first.abs();
        for layer in 0..layers {
            height += h;
            h *= growth;
            let next: Vec<Point> = p
                .iter()
                .zip(&normals)
                .enumerate()
                .map(|(i, (a, b))| std::array::from_fn(|k| a[k] + height * fractions[i] * b[k]))
                .collect();
            let off = layer * n;
            let mut shells = points[off..].to_vec();
            shells.extend_from_slice(&next);
            let walls = tris
                .iter()
                .copied()
                .flat_map(|t| [(t, 1), (t.map(|i| i + n), 2)]);
            let sides = rim
                .iter()
                .flat_map(|&[a, b]| [([a, b, b + n], 3), ([a, b + n, a + n], 3)]);
            let layer_skin = rmesh_cdt::volume::Surface::new(shells, walls.chain(sides))?;
            if let Some(other) = obstacle {
                layer_skin.disjoint(other)?;
            }
            for &[a, b, c] in &tris {
                cells.push(Cell::Prism([a, b, c, a + n, b + n, c + n].map(|i| off + i)))
            }
            points.extend(next);
        }
        if layers > 1 {
            // Check the complete exterior, including skirts connecting non-adjacent layers.
            let mut ids = std::collections::BTreeMap::new();
            let mut skin = Vec::new();
            let mut tris_out = Vec::new();
            let mut push = |t: [usize; 3]| {
                let f = t.map(|j| {
                    *ids.entry(j).or_insert_with(|| {
                        skin.push(points[j]);
                        skin.len() - 1
                    })
                });
                tris_out.push((f, 1))
            };
            for &t in &tris {
                push(t);
                push(t.map(|j| j + layers * n));
            }
            for k in 0..layers {
                for &[i, j] in &rim {
                    let (a, b) = (i + k * n, j + k * n);
                    push([a, b, b + n]);
                    push([a, b + n, a + n]);
                }
            }
            rmesh_cdt::volume::Surface::new(skin, tris_out)?;
        }
        HybridMesh::new(points, cells)
    };
    let mut fractions = vec![1.; n];
    let initial = match attempt(&fractions) {
        Ok(mesh) => return Ok(FittedLayers { mesh, fractions }),
        Err(e) => e,
    };
    let Some(minimum) = minimum else {
        return Err(initial);
    };
    // A segment-triangle ray query is only a step-size heuristic. It must
    // never replace the exact shell checks and prism Jacobian validation.
    for (i, (&origin, &dir)) in p.iter().zip(&normals).enumerate() {
        if let Some(other) = obstacle {
            for t in other.markers().keys() {
                if let Some(distance) = ray_hit(origin, dir, t.map(|j| other.points()[j])) {
                    fractions[i] = fractions[i].min((0.45 * distance / total).max(minimum))
                }
            }
        }
        for &t in &tris {
            if t.contains(&i) {
                continue;
            }
            if let Some(distance) = ray_hit(origin, dir, t.map(|j| p[j])) {
                fractions[i] = fractions[i].min((0.45 * distance / total).max(minimum))
            }
        }
    }
    // Limit jumps in adjacent heights without spreading the smallest
    // length to the entire patch.
    for _ in 0..4 {
        let prior = fractions.clone();
        for &[a, b] in uses.keys() {
            fractions[a] = fractions[a].min(prior[b] * 1.4);
            fractions[b] = fractions[b].min(prior[a] * 1.4);
        }
    }
    let mut factor = 1.;
    for _ in 0..18 {
        let scaled: Vec<_> = fractions
            .iter()
            .map(|x| (x * factor).max(minimum))
            .collect();
        if let Ok(mesh) = attempt(&scaled) {
            return Ok(FittedLayers {
                mesh,
                fractions: scaled,
            });
        }
        if factor <= minimum {
            break;
        }
        factor = (factor * 0.65).max(minimum);
    }
    if let Ok(mesh) = attempt(&vec![minimum; n]) {
        return Ok(FittedLayers {
            mesh,
            fractions: vec![minimum; n],
        });
    }
    Err("cannot fit valid layers above minimum retained thickness")
}
fn ray_hit(origin: [f64; 3], dir: [f64; 3], [a, b, c]: [[f64; 3]; 3]) -> Option<f64> {
    use rmesh_geometry::{cross, sub};
    let dot = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let u = sub(b, a);
    let v = sub(c, a);
    let h = cross(dir, v);
    let det = dot(u, h);
    if det == 0. {
        return None;
    }
    let s = sub(origin, a);
    let x = dot(s, h) / det;
    let q = cross(s, u);
    let y = dot(dir, q) / det;
    let t = dot(v, q) / det;
    (x >= -1e-12 && y >= -1e-12 && x + y <= 1. + 1e-12 && t > 0. && t.is_finite()).then_some(t)
}

/// Fit a wall against a separate, closed obstacle in the same coordinates.
pub fn fit_against(
    p: &[rmesh_core::Point],
    tris: Vec<[usize; 3]>,
    first: f64,
    growth: f64,
    layers: usize,
    minimum: f64,
    obstacle: &rmesh_cdt::volume::Surface,
) -> Result<FittedLayers> {
    if !(0. < minimum && minimum <= 1.) {
        return Err("invalid retained thickness");
    }
    build(
        p,
        tris,
        first,
        growth,
        layers,
        Some(minimum),
        Some(obstacle),
    )
}
/// Share every inner prism cap with exactly one tetrahedron.
/// The input must be the unmodified inward extrusion of a closed wall.
pub fn fill_core(wall: &HybridMesh, n: usize, budget: usize) -> Result<HybridMesh> {
    use rmesh_core::Cell;
    if n < 4 || wall.points().len() <= n || !wall.points().len().is_multiple_of(n) {
        return Err("invalid column count");
    }
    let off = wall.points().len() - n;
    let mut cap = Vec::new();
    for f in wall.faces().iter().filter(|f| f.neighbour.is_none()) {
        if f.nodes.iter().all(|&v| v < n) {
            continue;
        }
        if f.nodes.len() != 3 || f.nodes.iter().any(|&v| v < off) {
            return Err("core requires a closed wall");
        }
        cap.push(([f.nodes[0] - off, f.nodes[1] - off, f.nodes[2] - off], 1));
    }
    let s = rmesh_cdt::volume::Surface::new(wall.points()[off..].to_vec(), cap)?;
    let v = if budget > 0 {
        s.star_fill().or_else(|_| s.preserve_facets(budget))?
    } else {
        s.preserve_facets(0)?
    };
    let mut points = wall.points().to_vec();
    points.extend_from_slice(&v.mesh.points()[n..]);
    let mut cells = wall.cells().to_vec();
    cells.extend(
        v.mesh
            .cells()
            .iter()
            .map(|t| Cell::Tetrahedron(t.map(|i| off + i))),
    );
    let m = HybridMesh::new(points, cells)?;
    if m.faces()
        .iter()
        .any(|f| f.neighbour.is_none() && f.nodes.iter().any(|&v| v >= n))
    {
        return Err("unmatched core interface");
    }
    Ok(m)
}
