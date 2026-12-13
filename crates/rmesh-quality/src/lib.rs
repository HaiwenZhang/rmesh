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

/// Smallest and largest internal dihedral angles, degrees.
pub fn dihedrals(p: [Point; 4]) -> Result<[f64; 2]> {
    use rmesh_geometry::{area_vector, cross};
    if signed_measure(&p).is_none_or(|v| v <= 0.) {
        return Err("expected positive tetrahedron");
    }
    let [a, b, c, d] = p;
    let mut normals = Vec::new();
    for f in [[a, c, b], [a, b, d], [b, c, d], [c, a, d]] {
        let v = area_vector(&f).ok_or("bad face")?;
        let l = distance2(v, [0.; 3]).sqrt();
        if l == 0. {
            return Err("zero normal");
        }
        normals.push(v.map(|x| x / l))
    }
    let (mut lo, mut hi) = (180f64, 0f64);
    for (i, &u) in normals.iter().enumerate() {
        for &v in &normals[..i] {
            let sin = distance2(cross(u, v), [0.; 3]).sqrt();
            let cos = -u.iter().zip(v).map(|(a, b)| a * b).sum::<f64>();
            let theta = sin.atan2(cos).to_degrees();
            lo = lo.min(theta);
            hi = hi.max(theta);
        }
    }
    Ok([lo, hi])
}
pub fn angle_range(m: &rmesh_core::TetMesh) -> Result<[f64; 2]> {
    m.cells().iter().try_fold([180f64, 0f64], |[a, b], t| {
        let [lo, hi] = dihedrals(m.vertices(t))?;
        Ok([a.min(lo), b.max(hi)])
    })
}

/// Tet10 in Gmsh edge order. det J is cubic in barycentric coordinates.
/// Polarize the determinant; the 20 Bernstein coefficients bound det J
/// on the entire reference tetrahedron. This floating point test is
/// conservative: an inconclusive (non-positive) lower bound is rejected.
pub fn tet10_measure(x: [Point; 10]) -> Result<(f64, f64)> {
    let jac = [[0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
        .map(|xi| rmesh_geometry::tet10(xi).jacobian_columns(&x));
    let mut min = f64::INFINITY;
    let mut sum = 0.;
    for i in 0..4 {
        for j in i..4 {
            for k in j..4 {
                let mut coeff = 0.;
                for [a, b, c] in [
                    [i, j, k],
                    [i, k, j],
                    [j, i, k],
                    [j, k, i],
                    [k, i, j],
                    [k, j, i],
                ] {
                    let cross = rmesh_geometry::cross(jac[b][1], jac[c][2]);
                    coeff += jac[a][0].iter().zip(cross).map(|(x, y)| x * y).sum::<f64>() / 6.;
                }
                if !coeff.is_finite() || coeff <= 0. {
                    return Err("Tet10 Jacobian lower bound not positive");
                }
                min = min.min(coeff);
                sum += coeff;
            }
        }
    }
    Ok((sum / 120., min))
}

/// Count tetrahedra outside [margin, 180 - margin] degrees.
pub fn angle_violations(m: &rmesh_core::TetMesh, margin: f64) -> Result<usize> {
    if !(0. < margin && margin <= 90.) {
        return Err("expected angle margin in (0,90]");
    }
    m.cells().iter().try_fold(0, |n, t| {
        let [lo, hi] = dihedrals(m.vertices(t))?;
        Ok(n + usize::from(lo < margin || hi > 180. - margin))
    })
}
