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

/// Reference-element values and derivatives. Coordinates are xi, eta,
/// zeta relative to vertex 0. Gmsh Tri6/Tet10 edge ordering.
pub struct Basis<const N: usize, const D: usize> {
    pub values: [f64; N],
    pub derivatives: [[f64; D]; N],
}
fn lagrange<const N: usize, const D: usize>(xi: [f64; D], edges: &[(usize, usize)]) -> Basis<N, D> {
    let l = |i| {
        if i == 0 {
            1. - xi.iter().sum::<f64>()
        } else {
            xi[i - 1]
        }
    };
    let g = |i: usize, k: usize| {
        if i == 0 {
            -1.
        } else if i == k + 1 {
            1.
        } else {
            0.
        }
    };
    let mut values = [0.; N];
    let mut derivatives = [[0.; D]; N];
    for i in 0..=D {
        values[i] = l(i) * (2. * l(i) - 1.);
        derivatives[i] = std::array::from_fn(|k| (4. * l(i) - 1.) * g(i, k));
    }
    for (j, &(a, b)) in edges.iter().enumerate() {
        let i = D + 1 + j;
        values[i] = 4. * l(a) * l(b);
        derivatives[i] = std::array::from_fn(|k| 4. * (g(a, k) * l(b) + l(a) * g(b, k)));
    }
    Basis {
        values,
        derivatives,
    }
}
pub fn tri6(xi: [f64; 2]) -> Basis<6, 2> {
    lagrange(xi, &[(0, 1), (1, 2), (2, 0)])
}
pub fn tet10(xi: [f64; 3]) -> Basis<10, 3> {
    lagrange(xi, &[(0, 1), (1, 2), (2, 0), (0, 3), (2, 3), (1, 3)])
}
impl<const N: usize, const D: usize> Basis<N, D> {
    pub fn map(&self, points: &[Point; N]) -> Point {
        std::array::from_fn(|k| self.values.iter().zip(points).map(|(w, p)| w * p[k]).sum())
    }
    pub fn jacobian_columns(&self, points: &[Point; N]) -> [Point; D] {
        std::array::from_fn(|i| {
            std::array::from_fn(|k| {
                self.derivatives
                    .iter()
                    .zip(points)
                    .map(|(g, p)| g[i] * (p[k] - points[0][k]))
                    .sum()
            })
        })
    }
}
