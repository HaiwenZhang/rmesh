//! Planar Voronoi cells clipped to an axis-aligned rectangle.
use rmesh_core::{Point, Result, check_points};
pub fn clipped(sites: &[Point], lo: Point, hi: Point) -> Result<Vec<Vec<Point>>> {
    check_points(sites, true)?;
    check_points(&[lo, hi], true)?;
    if lo[0] >= hi[0] || lo[1] >= hi[1] {
        return Err("invalid rectangle");
    }
    let mut result = Vec::new();
    for &a in sites {
        let mut poly = vec![lo, [hi[0], lo[1], 0.], hi, [lo[0], hi[1], 0.]];
        for &b in sites {
            if b == a {
                continue;
            }
            let side = |p: Point| {
                (0..2)
                    .map(|j| (b[j] - a[j]) * ((p[j] - a[j]) - (b[j] - a[j]) * 0.5))
                    .sum::<f64>()
            };
            let mut out = Vec::new();
            for i in 0..poly.len() {
                let u = poly[i];
                let v = poly[(i + 1) % poly.len()];
                let (x, y) = (side(u), side(v));
                if x <= 0. {
                    out.push(u)
                }
                if (x < 0. && y > 0.) || (x > 0. && y < 0.) {
                    out.push(std::array::from_fn(|j| {
                        u[j] + (v[j] - u[j]) * (x / (x - y))
                    }));
                }
            }
            poly = out;
        }
        result.push(poly);
    }
    Ok(result)
}
