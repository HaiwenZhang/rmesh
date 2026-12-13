use super::{Options, Result};
use rmesh_geometry::distance2;
use std::fs;
pub fn run(input: &str, out: &str, opt: Options) -> Result<()> {
    if opt.smooth != 0 || opt.refine != 0 {
        return Err(
            "cdt3 uses --max-volume or --local, not uniform subdivision or smoothing".into(),
        );
    }
    let s = rmesh_io::load_surface(input)?;
    let budget = opt.budget.unwrap_or(256);
    let local = opt
        .local
        .as_deref()
        .map(|s| -> Result<[f64; 5]> {
            let v = s
                .split(',')
                .map(str::parse)
                .collect::<std::result::Result<Vec<f64>, _>>()?;
            let a: [f64; 5] = v
                .try_into()
                .map_err(|_| "expected --local x,y,z,radius,volume")?;
            if a.iter().any(|x| !x.is_finite()) || a[3] <= 0. || a[4] <= 0. {
                return Err("invalid local size field".into());
            }
            Ok(a)
        })
        .transpose()?;
    let global = opt.max_volume.unwrap_or(f64::MAX);
    if !global.is_finite() || global <= 0. {
        return Err("invalid maximum volume".into());
    }
    let limit_at = |p| {
        if let Some([x, y, z, r, limit]) = local
            && distance2(p, [x, y, z]) <= r * r
        {
            global.min(limit)
        } else {
            global
        }
    };
    if opt.angle_budget.is_some() && opt.angle.is_none() {
        return Err("--angle-budget requires --dihedral".into());
    }
    if opt.flip_passes.is_some() && opt.flip_target.is_none() && opt.angle.is_none() {
        return Err("--flip-passes needs --flip-target".into());
    }
    let mut v = if opt.strict {
        if opt.max_ratio.is_some()
            || opt.max_volume.is_some()
            || local.is_some()
            || opt.flip_target.is_some()
            || opt.angle.is_some()
        {
            return Err("fixed faces mode cannot modify constraints or flip cells".into());
        }
        s.preserve_facets(budget)?
    } else {
        rmesh_refine::adaptive::refine(&s, budget, opt.max_ratio, limit_at)?
    };
    if let Some(deg) = opt.relax {
        if opt.flip_target.is_some()
            || opt.angle.is_some()
            || opt.max_volume.is_some()
            || opt.max_ratio.is_some()
            || local.is_some()
        {
            return Err("use --relax-delaunay without sizing or non-Delaunay optimization".into());
        }
        let (mesh, moves) = rmesh_optimize::relax_delaunay(&v.mesh, deg, 12)?;
        println!(
            "legal moves={moves} angle violations {} -> {}",
            rmesh_quality::angle_violations(&v.mesh, deg)?,
            rmesh_quality::angle_violations(&mesh, deg)?
        );
        v.mesh = mesh;
    }
    if let Some(target) = opt.flip_target {
        let (optimized, stats) = rmesh_optimize::remove_slivers_with(
            &v.mesh,
            target,
            opt.flip_passes.unwrap_or(12),
            |points, volume| {
                rmesh_geometry::centroid(&points)
                    .is_some_and(|p| volume <= limit_at(p) * (1. + 1e-12))
                    && opt.max_ratio.is_none_or(|bound| {
                        rmesh_refine::adaptive::radius_edge(points) <= bound * (1. + 1e-12)
                    })
            },
        )?;
        println!(
            "below_target={}->{} passes={} flips_23={} flips_32={} flips_44={}",
            stats.before,
            stats.after,
            stats.passes,
            stats.two_three,
            stats.three_two,
            stats.four_four
        );
        v.mesh = optimized;
    }
    if let Some(deg) = opt.angle {
        let old = rmesh_quality::inspect(&v.mesh)?.min_quality;
        let accept = |p: [[f64; 3]; 4], vol: f64| {
            rmesh_quality::mean_ratio(&p).is_ok_and(|q| q >= old)
                && rmesh_geometry::centroid(&p).is_some_and(|x| vol <= limit_at(x) * (1. + 1e-12))
                && opt
                    .max_ratio
                    .is_none_or(|b| rmesh_refine::adaptive::radius_edge(p) <= b * (1. + 1e-12))
        };
        let (m, stats) =
            rmesh_optimize::improve_dihedrals(&v.mesh, deg, opt.flip_passes.unwrap_or(12), accept)?;
        let n = m.points().len();
        v.mesh = match opt.angle_budget {
            Some(b) if b > 0 && stats.after > 0 => {
                rmesh_optimize::repair_angles_with(&m, deg, b, accept)?
            }
            _ => m,
        };
        println!(
            "dihedral violations {} -> {} added={}",
            stats.before,
            rmesh_quality::angle_violations(&v.mesh, deg)?,
            v.mesh.points().len() - n
        );
    }
    if let Some(margin) = opt.angle_floor {
        let n = rmesh_quality::angle_violations(&v.mesh, margin)?;
        if n != 0 {
            return Err(format!("{n} cells violate the {margin} degree angular margin").into());
        }
    }
    println!(
        "dihedral_degrees={:?}",
        rmesh_quality::angle_range(&v.mesh)?
    );
    let m = &v.mesh;
    let report = rmesh_quality::inspect(m)?;
    let mut data = Vec::new();
    if out.ends_with(".msh") {
        rmesh_io::volume_msh(&v, &mut data)?
    } else if out.ends_with(".vtk") {
        rmesh_io::vtk(m, &mut data)?;
        eprintln!("VTK contains volume cells only; use .msh for patch IDs")
    } else {
        return Err("expected .msh or .vtk".into());
    }
    fs::write(out, data)?;
    if let Some(f) = opt.faces {
        let mut b = Vec::new();
        rmesh_io::volume_csv(&v, &mut b)?;
        fs::write(f, b)?
    }
    let largest = m
        .cells()
        .iter()
        .filter_map(|c| rmesh_geometry::signed_measure(&m.vertices(c)))
        .fold(0., f64::max);
    let ratio = m
        .cells()
        .iter()
        .map(|c| rmesh_refine::adaptive::radius_edge(m.vertices(c)))
        .fold(0., f64::max);
    println!(
        "points={} cells={} boundary={} volume={} largest={} radius_edge={ratio:.6} min_quality={:.6} edge_splits={} face_splits={} adaptive={}",
        m.points().len(),
        m.cells().len(),
        report.boundary_faces,
        report.total_measure,
        largest,
        report.min_quality,
        v.stats.edge_splits,
        v.stats.face_splits,
        v.stats.adaptive
    );
    Ok(())
}
