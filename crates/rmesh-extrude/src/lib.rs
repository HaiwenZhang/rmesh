//! Positive Z extrusion of an XY mesh. Levels are absolute z coordinates.
use rmesh_core::Result;
use rmesh_hybrid::{Cell, HybridMesh};
pub fn layers(base: &HybridMesh, z: &[f64]) -> Result<HybridMesh> {
    if base.dim() != 2
        || z.len() < 2
        || !z.iter().all(|x| x.is_finite())
        || z.windows(2).any(|w| w[0] >= w[1])
    {
        return Err("need XY mesh and increasing z levels");
    }
    let n = base.points().len();
    if n.saturating_mul(z.len()) > 2_000_000
        || base.cells().len().saturating_mul(z.len() - 1) > 1_000_000
    {
        return Err("extrusion size limit");
    }
    let points = z
        .iter()
        .flat_map(|&h| base.points().iter().map(move |&[x, y, _]| [x, y, h]))
        .collect();
    let mut cells = Vec::new();
    for l in 0..z.len() - 1 {
        let off = l * n;
        for c in base.cells() {
            cells.push(match *c {
                Cell::Triangle([a, b, c]) => {
                    Cell::Prism([a, b, c, a + n, b + n, c + n].map(|i| i + off))
                }
                Cell::Quadrangle([a, b, c, d]) => {
                    Cell::Hexahedron([a, b, c, d, a + n, b + n, c + n, d + n].map(|i| i + off))
                }
                _ => return Err("expected 2D base"),
            })
        }
    }
    HybridMesh::new(points, cells)
}
