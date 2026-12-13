//! Axis-aligned rectangles and boxes with uniform spacing.
use rmesh_core::Result;
use rmesh_hybrid::{Cell, HybridMesh};
pub fn rectangle([w, h]: [f64; 2], [nx, ny]: [usize; 2]) -> Result<HybridMesh> {
    if nx == 0 || ny == 0 || nx.saturating_mul(ny) > 1_000_000 || w <= 0. || h <= 0. {
        return Err("invalid rectangle size or divisions");
    }
    let points = (0..=ny)
        .flat_map(|j| {
            (0..=nx).map(move |i| [w * i as f64 / nx as f64, h * j as f64 / ny as f64, 0.])
        })
        .collect();
    let cells = (0..ny)
        .flat_map(|j| {
            (0..nx).map(move |i| {
                let k = j * (nx + 1) + i;
                Cell::Quadrangle([k, k + 1, k + nx + 2, k + nx + 1])
            })
        })
        .collect();
    HybridMesh::new(points, cells)
}
pub fn cuboid([w, h, d]: [f64; 3], [nx, ny, nz]: [usize; 3]) -> Result<HybridMesh> {
    if nz == 0 || nz > 1_000_000 || nx.saturating_mul(ny).saturating_mul(nz) > 1_000_000 {
        return Err("invalid box divisions");
    }
    let base = rectangle([w, h], [nx, ny])?;
    let levels: Vec<_> = (0..=nz).map(|i| d * i as f64 / nz as f64).collect();
    rmesh_extrude::layers(&base, &levels)
}
