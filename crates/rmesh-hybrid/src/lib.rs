//! Validated convex, planar-faced meshes with one topological dimension.
pub use rmesh_core::Cell;
use rmesh_core::{Point, Result, TetMesh, TriMesh, check_points};
use rmesh_geometry::{area_vector, centroid, distance2};
use rmesh_predicates::{orient2d, orient3d};
use rmesh_quality::{Report, mean_ratio};
use rmesh_topology::Face;
use std::collections::{BTreeMap, BTreeSet};
#[derive(Debug)]
pub struct HybridMesh {
    points: Vec<Point>,
    cells: Vec<Cell>,
    faces: Vec<Face>,
    report: Report,
    metrics: Vec<Metric>,
}
#[derive(Debug, Clone, Copy)]
pub struct Metric {
    pub measure: f64,
    pub quality: f64,
}
impl HybridMesh {
    pub fn points(&self) -> &[Point] {
        &self.points
    }
    pub fn cells(&self) -> &[Cell] {
        &self.cells
    }
    pub fn faces(&self) -> &[Face] {
        &self.faces
    }
    pub fn dim(&self) -> usize {
        self.cells[0].dim()
    }
    pub fn report(&self) -> &Report {
        &self.report
    }
    pub fn metrics(&self) -> &[Metric] {
        &self.metrics
    }
    pub fn from_tri(m: &TriMesh) -> Result<Self> {
        Self::new(
            m.points().to_vec(),
            m.cells().iter().copied().map(Cell::Triangle).collect(),
        )
    }
    pub fn from_tet(m: &TetMesh) -> Result<Self> {
        Self::new(
            m.points().to_vec(),
            m.cells().iter().copied().map(Cell::Tetrahedron).collect(),
        )
    }
    pub fn new(points: Vec<Point>, cells: Vec<Cell>) -> Result<Self> {
        let dim = cells.first().ok_or("empty hybrid mesh")?.dim();
        check_points(&points, dim == 2)?;
        let mut seen = BTreeSet::new();
        let mut map = BTreeMap::<Vec<usize>, Face>::new();
        let mut metrics = Vec::new();
        for (owner, c) in cells.iter().enumerate() {
            if c.dim() != dim {
                return Err("cannot mix surface and volume cells");
            }
            let mut ids = c.nodes().to_vec();
            ids.sort_unstable();
            if ids.iter().any(|&j| j >= points.len())
                || ids.windows(2).any(|w| w[0] == w[1])
                || !seen.insert(ids)
            {
                return Err("invalid or duplicate cell");
            }
            metrics.push(metric(&points, c)?);
            for nodes in c.faces() {
                let mut key = nodes.clone();
                key.sort_unstable();
                if let Some(f) = map.get_mut(&key) {
                    let n = nodes.len();
                    let reversed = if n == 2 {
                        nodes[0] == f.nodes[1]
                    } else {
                        (0..n).any(|i| (0..n).all(|j| nodes[j] == f.nodes[(i + n - j) % n]))
                    };
                    if !reversed || f.neighbour.replace(owner).is_some() {
                        return Err("inconsistent or nonmanifold facet");
                    }
                } else {
                    map.insert(
                        key,
                        Face {
                            nodes,
                            owner,
                            neighbour: None,
                        },
                    );
                }
            }
        }
        // A triangular half of an unsplit quadrilateral is not a valid neighbour.
        if dim == 3 {
            for key in map.keys().filter(|k| k.len() == 4) {
                for i in 0..4 {
                    let mut tri = key.clone();
                    tri.remove(i);
                    if map.contains_key(&tri) {
                        return Err("nonconforming quad/triangle interface");
                    }
                }
            }
        }
        let faces: Vec<_> = map.into_values().collect();
        let boundary_faces = faces.iter().filter(|f| f.neighbour.is_none()).count();
        let report = Report {
            boundary_faces,
            interior_faces: faces.len() - boundary_faces,
            total_measure: metrics.iter().map(|q| q.measure).sum(),
            min_quality: metrics.iter().map(|q| q.quality).fold(1., f64::min),
        };
        Ok(Self {
            points,
            cells,
            faces,
            report,
            metrics,
        })
    }
}
/// Oriented area vector, or outward edge normal scaled by length in 2D.
pub fn vector(p: &[Point]) -> Result<Point> {
    if let [a, b, c, d] = *p {
        let x = area_vector(&[a, b, c]).ok_or("bad triangle")?;
        let y = area_vector(&[a, c, d]).ok_or("bad triangle")?;
        return Ok(std::array::from_fn(|i| x[i] + y[i]));
    }
    area_vector(p).ok_or("bad facet")
}
fn metric(points: &[Point], cell: &Cell) -> Result<Metric> {
    let p: Vec<_> = cell.nodes().iter().map(|&j| points[j]).collect();
    if cell.dim() == 2 {
        let n = p.len();
        let mut sum = 0.;
        for i in 0..n {
            if orient2d(p[i], p[(i + 1) % n], p[(i + 2) % n]) <= 0. {
                return Err("inverted or nonconvex planar cell");
            }
            sum += distance2(p[i], p[(i + 1) % n]);
        }
        let measure = vector(&p)?[2];
        let quality = if n == 3 {
            mean_ratio(&p)?
        } else {
            4. * measure / sum
        };
        return Ok(Metric { measure, quality });
    }
    if matches!(cell, Cell::Prism(_)) {
        return wedge(&p);
    }
    let center = centroid(&p).ok_or("empty cell")?;
    let mut measure = 0.;
    let mut area = 0.;
    for f in cell.faces() {
        let v: Vec<_> = f.iter().map(|&j| points[j]).collect();
        let n = v.len();
        if n == 4 {
            let scale = (0..4)
                .map(|i| distance2(v[i], v[(i + 1) % 4]))
                .fold(0., f64::max)
                .sqrt();
            if orient3d(v[0], v[1], v[2], v[3]).abs() > 1e-10 * scale.powi(3) {
                return Err("warped quadrilateral face");
            }
        }
        for i in 0..if n == 3 { 1 } else { 4 } {
            let (a, b, c) = (v[i], v[(i + 1) % n], v[(i + 2) % n]);
            for &j in cell.nodes() {
                if !f.contains(&j) && orient3d(points[j], a, b, c) <= 0. {
                    return Err("inverted, degenerate or nonconvex volume cell");
                }
            }
        }
        for k in 1..n - 1 {
            measure += orient3d(center, v[0], v[k], v[k + 1]) / 6.;
        }
        area += distance2(vector(&v)?, [0.; 3]).sqrt();
    }
    if measure <= 0. || area <= 0. {
        return Err("collapsed cell");
    }
    // Normalize volume/surface^1.5 by an equal-edge reference polyhedron.
    let quality = match cell {
        Cell::Tetrahedron(_) => mean_ratio(&p)?,
        Cell::Hexahedron(_) => measure * (6. / area).powf(1.5),
        Cell::Prism(_) => measure * ((3. + 3f64.sqrt() / 2.) / area).powf(1.5) * 4. / 3f64.sqrt(),
        Cell::Pyramid(_) => measure * ((1. + 3f64.sqrt()) / area).powf(1.5) * 3. * 2f64.sqrt(),
        _ => return Err("unsupported cell"),
    };
    Ok(Metric {
        measure,
        quality: quality.min(1.),
    })
}

// The wedge map has an affine Jacobian determinant in the triangular
// coordinates and a quadratic in z. Test all three corner polynomials,
// including any internal minimum, and integrate exactly with Simpson's rule.
fn wedge(v: &[Point]) -> Result<Metric> {
    let mut sum = 0.;
    for i in 0..3 {
        let jac = |t: f64| {
            let at = |j: usize| -> Point {
                std::array::from_fn(|k| v[j][k] + t * (v[j + 3][k] - v[j][k]))
            };
            let u = rmesh_geometry::sub(at(1), at(0));
            let w = rmesh_geometry::sub(at(2), at(0));
            let d = rmesh_geometry::sub(v[i + 3], v[i]);
            orient3d([0.; 3], u, w, d)
        };
        let (l, m, r) = (jac(0.), jac(0.5), jac(1.));
        let a = 2. * (l + r - 2. * m);
        let b = r - l - a;
        if l <= 0.
            || m <= 0.
            || r <= 0.
            || (a > 0. && b < 0. && b > -2. * a && jac(-b / (2. * a)) <= 0.)
        {
            return Err("folded prism layer");
        }
        sum += l + 4. * m + r;
    }
    let measure = sum / 36.;
    let mut area = 0.;
    for f in Cell::Prism([0, 1, 2, 3, 4, 5]).faces() {
        let p: Vec<_> = f.iter().map(|&i| v[i]).collect();
        for i in 1..p.len() - 1 {
            area += distance2(vector(&[p[0], p[i], p[i + 1]])?, [0.; 3]).sqrt();
        }
    }
    Ok(Metric {
        measure,
        quality: (measure * ((3. + 3f64.sqrt() / 2.) / area).powf(1.5) * 4. / 3f64.sqrt()).min(1.),
    })
}
