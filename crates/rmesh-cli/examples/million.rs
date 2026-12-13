//! Deterministic point-cloud test. No input files or external dependencies.
use std::time::Instant;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let count: usize = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "155000".into())
        .parse()?;
    let mut state = 1267u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 11) as f64 / 9007199254740992.
    };
    let points: Vec<[f64; 3]> = (0..count).map(|_| [next(), next(), next()]).collect();
    let now = Instant::now();
    let m = rmesh_delaunay::tetrahedralize_morton(points)?;
    let build = now.elapsed();
    let mut volume = 0.;
    let mut min = f64::INFINITY;
    for t in m.cells() {
        let v = rmesh_geometry::signed_measure(&m.vertices(t)).ok_or("invalid measure")?;
        if v <= 0. || !v.is_finite() {
            return Err("inverted cell".into());
        }
        min = min.min(v);
        volume += v;
    }
    let mut faces = Vec::with_capacity(4 * m.cells().len());
    let mut seen = vec![false; count];
    for (i, t) in m.cells().iter().enumerate() {
        for k in 0..4 {
            seen[t[k]] = true;
            let mut f = [t[(k + 1) % 4], t[(k + 2) % 4], t[(k + 3) % 4]];
            f.sort_unstable();
            faces.push((f, i, t[k]));
        }
    }
    if seen.contains(&false) {
        return Err("unused point".into());
    }
    faces.sort_unstable();
    let mut hull = 0;
    let mut internal = 0;
    for group in faces.chunk_by(|a, b| a.0 == b.0) {
        match group {
            [_] => hull += 1,
            [(face, i, u), (_, _, v)] => {
                let [x, y, z] = face.map(|k| m.points()[k]);
                let [a, b, c, d] = m.vertices(&m.cells()[*i]);
                let q = m.points()[*v];
                if rmesh_predicates::orientation_sign(x, y, z, q)
                    == rmesh_predicates::orientation_sign(x, y, z, m.points()[*u])
                    || rmesh_predicates::in_open_sphere(a, b, c, d, q)
                {
                    return Err("illegal internal face".into());
                }
                internal += 1;
            }
            _ => return Err("nonmanifold mesh".into()),
        }
    }
    println!(
        "boundary={hull} interior={internal} all points used, all interior faces locally Delaunay"
    );
    println!(
        "points={} tets={} build={:.3}s total={:.3}s volume={volume} smallest={min:e}",
        m.points().len(),
        m.cells().len(),
        build.as_secs_f64(),
        now.elapsed().as_secs_f64()
    );
    Ok(())
}
