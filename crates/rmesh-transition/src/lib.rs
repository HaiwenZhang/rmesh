//! Cap a structured or unstructured quad extrusion with a pyramid/tet layer.
use rmesh_core::{Point, Result};
use rmesh_hybrid::{Cell, HybridMesh};
pub fn pyramid(points: [Point; 5]) -> Result<HybridMesh> {
    HybridMesh::new(points.to_vec(), vec![Cell::Pyramid([0, 1, 2, 3, 4])])
}
/// Extrude from 0 to seam as hexes, then cone the upper block's faces to
/// its center. Adjacent sides use the same lower-ID to opposite-top diagonal.
pub fn cap(base: &HybridMesh, seam: f64, top: f64) -> Result<HybridMesh> {
    if top <= seam || !top.is_finite() {
        return Err("top must exceed seam");
    }
    let lower = rmesh_extrude::layers(base, &[0., seam])?;
    let n = base.points().len();
    let mut p = lower.points().to_vec();
    let mut cells = lower.cells().to_vec();
    p.extend(base.points().iter().map(|&[x, y, _]| [x, y, top]));
    for c in base.cells() {
        let Cell::Quadrangle(nodes) = *c else {
            return Err("transition needs a quad base");
        };
        let bottom = nodes.map(|i| i + n);
        let upper = nodes.map(|i| i + 2 * n);
        let center = p.len();
        p.push([
            nodes.iter().map(|&i| p[i][0]).sum::<f64>() / 4.,
            nodes.iter().map(|&i| p[i][1]).sum::<f64>() / 4.,
            (seam + top) / 2.,
        ]);
        let [a, b, c, d] = bottom;
        cells.push(Cell::Pyramid([a, b, c, d, center]));
        let mut split = |[a, b, c, d]: [usize; 4]| {
            for [x, y, z] in if a.min(c) < b.min(d) {
                [[a, b, c], [a, c, d]]
            } else {
                [[b, c, d], [b, d, a]]
            } {
                cells.push(Cell::Tetrahedron([center, x, y, z]));
            }
        };
        split(upper);
        for i in 0..4 {
            let j = (i + 1) % 4;
            split([bottom[i], bottom[j], upper[j], upper[i]])
        }
    }
    HybridMesh::new(p, cells)
}
