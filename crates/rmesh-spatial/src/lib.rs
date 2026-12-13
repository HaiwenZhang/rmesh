//! Static k-d tree. Equal distances prefer the lowest original index.
use rmesh_core::{Point, Result, check_points};
use rmesh_geometry::distance2;
pub struct Index<'a> {
    points: &'a [Point],
    ids: Vec<usize>,
}
fn partition(ids: &mut [usize], points: &[Point], axis: usize) {
    if ids.is_empty() {
        return;
    }
    let (l, _, r) = ids.select_nth_unstable_by(ids.len() / 2, |&a, &b| {
        points[a][axis].total_cmp(&points[b][axis])
    });
    partition(l, points, (axis + 1) % 3);
    partition(r, points, (axis + 1) % 3);
}
impl<'a> Index<'a> {
    pub fn new(points: &'a [Point]) -> Result<Self> {
        check_points(points, false)?;
        let mut ids: Vec<_> = (0..points.len()).collect();
        partition(&mut ids, points, 0);
        Ok(Self { points, ids })
    }
    pub fn nearest(&self, q: Point) -> Option<usize> {
        if self.ids.is_empty() || check_points(&[q], false).is_err() {
            return None;
        }
        let mut best = (f64::INFINITY, usize::MAX);
        self.visit(&self.ids, 0, q, &mut best);
        Some(best.1)
    }
    fn visit(&self, ids: &[usize], axis: usize, q: Point, best: &mut (f64, usize)) {
        if ids.is_empty() {
            return;
        }
        let (l, rest) = ids.split_at(ids.len() / 2);
        let id = rest[0];
        let r = &rest[1..];
        let d = distance2(q, self.points[id]);
        if (d, id) < *best {
            *best = (d, id)
        }
        let delta = q[axis] - self.points[id][axis];
        let (near, far) = if delta < 0. { (l, r) } else { (r, l) };
        let a = (axis + 1) % 3;
        self.visit(near, a, q, best);
        if delta * delta <= best.0 {
            self.visit(far, a, q, best)
        }
    }
}
