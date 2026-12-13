//! Euclidean measurements.
use rmesh_core::Point;
use rmesh_predicates::{orient2d, orient3d};
pub fn distance2(a: Point, b: Point) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum()
}
pub fn centroid(p: &[Point]) -> Option<Point> {
    if p.is_empty() {
        return None;
    }
    Some(std::array::from_fn(|i| {
        p.iter().map(|v| v[i]).sum::<f64>() / p.len() as f64
    }))
}
pub fn signed_measure(p: &[Point]) -> Option<f64> {
    match *p {
        [a, b, c] => Some(orient2d(a, b, c) / 2.),
        [a, b, c, d] => Some(orient3d(a, b, c, d) / 6.),
        _ => None,
    }
}
pub fn cross(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        a[j] * b[k] - a[k] * b[j]
    })
}
pub fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
/// Outward area vector for a CCW edge or an outward-wound triangle.
pub fn area_vector(f: &[Point]) -> Option<Point> {
    match *f {
        [a, b] => Some([b[1] - a[1], a[0] - b[0], 0.]),
        [a, b, c] => Some(cross(sub(b, a), sub(c, a)).map(|x| x / 2.)),
        _ => None,
    }
}
