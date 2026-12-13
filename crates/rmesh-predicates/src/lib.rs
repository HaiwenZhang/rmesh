//! Floating-point expansions for determinant signs on rmesh-core's coordinate range.
//! Positive orientation means CCW in 2D or det(b-a,c-a,d-a)>0 in 3D.
use rmesh_core::Point;
#[derive(Clone, Default)]
struct Sum(Vec<f64>);
impl Sum {
    // Insert a scalar with error-free addition, keeping low components first.
    fn push(&mut self, mut x: f64) {
        let mut n = 0;
        for i in 0..self.0.len() {
            let y = self.0[i];
            let s = x + y;
            let b = s - x;
            let e = (x - (s - b)) + (y - b);
            if e != 0. {
                self.0[n] = e;
                n += 1;
            }
            x = s;
        }
        self.0.truncate(n);
        if x != 0. {
            self.0.push(x)
        }
    }
    fn diff(a: f64, b: f64) -> Self {
        let mut v = Self::default();
        v.push(a);
        v.push(-b);
        v
    }
    fn add_product(&mut self, a: &Self, b: &Self, sign: f64) {
        for &x in &a.0 {
            for &y in &b.0 {
                let hi = x * y;
                let lo = x.mul_add(y, -hi);
                self.push(sign * lo);
                self.push(sign * hi);
            }
        }
    }
    fn value(self) -> f64 {
        self.0.into_iter().sum()
    }
}
fn det(m: &[[Sum; 4]], mask: u8) -> Sum {
    if m.len() == 1 {
        return m[0][mask.trailing_zeros() as usize].clone();
    }
    let mut s = Sum::default();
    let mut sign = 1.;
    for j in 0..4 {
        if mask & (1 << j) != 0 {
            let a = &m[0][j];
            if !a.0.is_empty() {
                s.add_product(a, &det(&m[1..], mask ^ (1 << j)), sign)
            }
            sign = -sign;
        }
    }
    s
}
fn evaluate(rows: &[Point], origin: Point, dim: usize) -> f64 {
    let mut m: [[Sum; 4]; 4] = std::array::from_fn(|_| Default::default());
    for (r, p) in m.iter_mut().zip(rows) {
        let mut norm = Sum::default();
        for j in 0..dim {
            r[j] = Sum::diff(p[j], origin[j]);
            if rows.len() > dim {
                norm.add_product(&r[j], &r[j], 1.);
            }
        }
        if rows.len() > dim {
            r[dim] = norm;
        }
    }
    let v = det(&m[..rows.len()], (1 << rows.len()) - 1).value();
    if dim == 3 { -v } else { v }
}
pub fn orient2d(a: Point, b: Point, c: Point) -> f64 {
    evaluate(&[a, b], c, 2)
}
pub fn orient3d(a: Point, b: Point, c: Point, d: Point) -> f64 {
    evaluate(&[a, b, c], d, 3)
}
/// Positive inside, for a CCW triangle.
pub fn incircle(a: Point, b: Point, c: Point, p: Point) -> f64 {
    evaluate(&[a, b, c], p, 2)
}
/// Positive inside, for a positively oriented tetrahedron.
pub fn insphere(a: Point, b: Point, c: Point, d: Point, p: Point) -> f64 {
    evaluate(&[a, b, c, d], p, 3)
}
// Sign-only filters. On check_points' range every nonzero coordinate difference
// is >= 2^-152. Products through degree five stay in the normal f64 range.
// A 4x4 lifted determinant expands into 72 degree-five monomials; each passes
// through fewer than 32 rounded operations, including the input differences.
// Use a deliberately loose absolute bound, falling back near cancellation.
fn triple(a: Point, b: Point, c: Point) -> f64 {
    a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}
fn delta(p: Point, q: Point) -> Point {
    [p[0] - q[0], p[1] - q[1], p[2] - q[2]]
}
fn max_coord(v: Point) -> f64 {
    v[0].abs().max(v[1].abs()).max(v[2].abs())
}
fn norm2(v: Point) -> f64 {
    v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
}
/// Only for the sign of the determinant, not for computing the volume.
pub fn orientation_sign(a: Point, b: Point, c: Point, d: Point) -> std::cmp::Ordering {
    let (x, y, z) = (delta(b, a), delta(c, a), delta(d, a));
    let m = max_coord(x).max(max_coord(y)).max(max_coord(z));
    let value = triple(x, y, z);
    let v = if value.abs() > 1e-13 * m.powi(3) {
        value
    } else {
        orient3d(a, b, c, d)
    };
    if v > 0. {
        std::cmp::Ordering::Greater
    } else if v < 0. {
        std::cmp::Ordering::Less
    } else {
        std::cmp::Ordering::Equal
    }
}
/// For a positive tetrahedron, ties are outside the open ball.
pub fn in_open_sphere(a: Point, b: Point, c: Point, d: Point, q: Point) -> bool {
    let (w, x, y, z) = (delta(a, q), delta(b, q), delta(c, q), delta(d, q));
    let m = max_coord(w)
        .max(max_coord(x))
        .max(max_coord(y))
        .max(max_coord(z));
    let v = norm2(w) * triple(x, y, z) - norm2(x) * triple(w, y, z) + norm2(y) * triple(w, x, z)
        - norm2(z) * triple(w, x, y);
    if v.abs() > 1e-12 * m.powi(5) {
        v > 0.
    } else {
        insphere(a, b, c, d, q) > 0.
    }
}

#[cfg(test)]
mod filter_tests {
    use super::*;
    #[test]
    fn signs_match_expansions() {
        let mut state = 9u64;
        for scale in [1e-25, 1., 1e25] {
            for _ in 0..256 {
                let [a, b, c, d, e]: [Point; 5] = std::array::from_fn(|_| {
                    std::array::from_fn(|_| {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                        ((state >> 32) as i32 as f64 / 2147483648.) * scale
                    })
                });
                assert_eq!(
                    orientation_sign(a, b, c, d),
                    orient3d(a, b, c, d).partial_cmp(&0.).unwrap()
                );
                assert_eq!(in_open_sphere(a, b, c, d, e), insphere(a, b, c, d, e) > 0.);
            }
        }
    }
    #[test]
    fn ties_and_near_ties_match() {
        let a = [0.; 3];
        let b = [1., 0., 0.];
        let c = [0., 1., 0.];
        let d = [0., 0., 1.];
        for z in [1f64.next_down(), 1., 1f64.next_up()] {
            let e = [1., 1., z];
            assert_eq!(in_open_sphere(a, b, c, d, e), insphere(a, b, c, d, e) > 0.);
            let v = [1., 1., z - 1.];
            assert_eq!(
                orientation_sign(a, b, c, v),
                orient3d(a, b, c, v).partial_cmp(&0.).unwrap()
            );
        }
    }
}
