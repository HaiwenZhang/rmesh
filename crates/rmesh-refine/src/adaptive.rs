//! Volume-driven Delaunay refinement for a closed triangulated domain.
use rmesh_cdt::volume::{Site, Surface, Volume, strict_inside};
use rmesh_core::{Point, Result};
use rmesh_geometry::{centroid, cross, distance2, sub};
use rmesh_predicates::orient3d;
/// Solve the perpendicular-bisector equations using a translated local frame.
fn circumcenter([a, b, c, d]: [Point; 4]) -> Point {
    let [u, v, w] = [b, c, d].map(|q| sub(q, a));
    let [x, y, z] = [cross(v, w), cross(w, u), cross(u, v)];
    let denom = 2. * orient3d(a, b, c, d);
    std::array::from_fn(|i| {
        a[i] + (distance2(a, b) * x[i] + distance2(a, c) * y[i] + distance2(a, d) * z[i]) / denom
    })
}
/// The size field returns an upper bound on tetrahedron volume at its barycenter.
pub fn by_volume(s: &Surface, budget: usize, limit: impl Fn(Point) -> f64) -> Result<Volume> {
    refine(s, budget, None, limit)
}
/// Circumradius divided by shortest edge, for a positive tetrahedron.
pub fn radius_edge(v: [Point; 4]) -> f64 {
    let mut shortest = f64::INFINITY;
    for i in 0..4 {
        for j in i + 1..4 {
            shortest = shortest.min(distance2(v[i], v[j]))
        }
    }
    let r = distance2(circumcenter(v), v[0]).sqrt() / shortest.sqrt();
    if r.is_finite() { r } else { f64::INFINITY }
}
/// Refine until both the volume field and optional radius-edge bound are met.
pub fn refine(
    s: &Surface,
    budget: usize,
    max_ratio: Option<f64>,
    limit: impl Fn(Point) -> f64,
) -> Result<Volume> {
    if max_ratio.is_some_and(|x| !x.is_finite() || x < (3f64 / 8.).sqrt()) {
        return Err("invalid radius-edge bound");
    }
    s.generate_with(budget, |mesh| {
        let mut worst = 1. + 1e-12;
        let mut target = None;
        for c in mesh.cells() {
            let v = mesh.vertices(c);
            let [a, b, c1, d] = v;
            let max = limit(centroid(&v).ok_or("empty cell")?);
            if !max.is_finite() || max <= 0. {
                return Err("maximum volume must be positive and finite");
            }
            let ratio = (orient3d(a, b, c1, d) / 6.) / max;
            let ratio = if let Some(bound) = max_ratio {
                ratio.max(radius_edge(v) / bound)
            } else {
                ratio
            };
            if ratio > worst {
                worst = ratio;
                target = Some(c)
            }
        }
        let Some(t) = target else { return Ok(None) };
        let v = mesh.vertices(t);
        let q = circumcenter(v);
        if q.iter()
            .all(|x| x.is_finite() && (x.abs() >= 1e-30 || *x == 0.) && x.abs() <= 1e30)
            && strict_inside(v, q)
        {
            return Ok(Some(Site::Interior(q)));
        }
        // Outside circumcenters can cross the PLC. Bisect the longest edge instead.
        let mut edge = [0, 1];
        let mut max = 0.;
        for i in 0..4 {
            for j in i + 1..4 {
                let d = distance2(v[i], v[j]);
                if d > max {
                    max = d;
                    edge = [t[i], t[j]]
                }
            }
        }
        Ok(Some(Site::Midpoint(edge)))
    })
}
