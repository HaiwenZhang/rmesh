//! Normalized mean ratio is one for an equilateral simplex.
use rmesh_core::{Mesh, Point, Result};
use rmesh_geometry::{distance2, signed_measure};
use rmesh_topology::facets;
#[derive(Debug)]
pub struct Report {
    pub total_measure: f64,
    pub min_quality: f64,
    pub boundary_faces: usize,
    pub interior_faces: usize,
}
pub fn mean_ratio(v: &[Point]) -> Result<f64> {
    let m = signed_measure(v).ok_or("unsupported cell")?;
    if m <= 0. {
        return Err("nonpositive cell");
    }
    let sum: f64 = v
        .iter()
        .enumerate()
        .map(|(i, &a)| v[..i].iter().map(|&b| distance2(a, b)).sum::<f64>())
        .sum();
    Ok(if v.len() == 3 {
        4. * 3f64.sqrt() * m / sum
    } else {
        12. * (3. * m).powf(2. / 3.) / sum
    })
}
pub fn inspect<const N: usize>(m: &Mesh<N>) -> Result<Report> {
    let faces = facets(m)?;
    let boundary_faces = faces.iter().filter(|f| f.neighbour.is_none()).count();
    let mut r = Report {
        total_measure: 0.,
        min_quality: 1.,
        boundary_faces,
        interior_faces: faces.len() - boundary_faces,
    };
    for c in m.cells() {
        let v = m.vertices(c);
        r.min_quality = r.min_quality.min(mean_ratio(&v)?);
        r.total_measure += signed_measure(&v).ok_or("unsupported cell")?;
    }
    Ok(r)
}
