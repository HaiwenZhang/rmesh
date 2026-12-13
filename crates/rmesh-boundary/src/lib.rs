//! Graded wall-normal layers above a flat XY wall.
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
