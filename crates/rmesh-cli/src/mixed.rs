use super::{Options, Result};
use rmesh_hybrid::{Cell, HybridMesh};
use rmesh_io::{hybrid_csv, hybrid_msh, hybrid_vtk, read_hybrid_msh, read_hybrid_vtk, read_points};
use std::{fs, path::Path};
pub const HELP: &str = "rmesh MODE INPUT OUTPUT [--refine N] [--faces out.csv]
  cdt3 surface.obj             [--max-volume V] [--max-ratio R] [--flip-target Q] [--flip-passes N] [--local x,y,z,r,V] [--budget N]
  tri|polygon|tet points.txt    XY points, XY ring or XYZ points (convex hull)
  quad W,H,NX,NY                structured rectangle
  hex W,H,D,NX,NY,NZ            structured box
  recombine ring.txt|in.msh     pair triangles [--quality 0.4]
  extrude base.msh              --levels 0,0.5,1
  layers base.msh               --layer FIRST,GROWTH,COUNT
  transition quads.msh          --levels SEAM,TOP
  pyramid points.txt            four base points followed by apex
  msh2|msh3 in.msh              read MSH 2.2
  vtk in.vtk                    read legacy ASCII
OUTPUT: .msh or .vtk. --smooth N only for simplices.";
fn base(path: &str) -> Result<HybridMesh> {
    if path.ends_with(".vtk") {
        return Ok(read_hybrid_vtk(&fs::read_to_string(path)?)?);
    }
    if path.ends_with(".msh") {
        return Ok(read_hybrid_msh(&fs::read(path)?, 2)?);
    }
    Ok(HybridMesh::from_tri(&rmesh_cdt::polygon(read_points(
        &fs::read_to_string(path)?,
        2,
    )?)?)?)
}
fn fields<const N: usize>(s: &str) -> Result<[&str; N]> {
    s.split(',')
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| HELP.into())
}
pub fn run(cmd: &str, input: &str, out: &str, opt: Options) -> Result<()> {
    let levels = || -> Result<Vec<f64>> {
        Ok(opt
            .levels
            .as_deref()
            .ok_or("missing --levels")?
            .split(',')
            .map(str::parse)
            .collect::<std::result::Result<_, _>>()?)
    };
    if matches!(cmd, "msh2" | "msh3") {
        if opt.refine == 0 && opt.smooth == 0 && out.ends_with(".msh") {
            let doc =
                rmesh_io::MshDocument::read(&fs::read(input)?, if cmd == "msh2" { 2 } else { 3 })?;
            let mut data = Vec::new();
            doc.write(&mut data)?;
            fs::write(out, data)?;
            if let Some(file) = opt.faces {
                let mut b = Vec::new();
                hybrid_csv(doc.mesh(), &mut b)?;
                fs::write(file, b)?
            }
            println!(
                "points={} cells={} groups={} measure={}",
                doc.mesh().points().len(),
                doc.mesh().cells().len(),
                doc.tags().names.len(),
                doc.mesh().report().total_measure
            );
            return Ok(());
        }
        eprintln!("warning: conversion or topology changes discard original MSH tags and fields");
    }
    let mut m = match cmd {
        "quad" => {
            let [w, h, x, y] = fields(input)?;
            rmesh_structured::rectangle([w.parse()?, h.parse()?], [x.parse()?, y.parse()?])?
        }
        "hex" => {
            let [w, h, d, x, y, z] = fields(input)?;
            rmesh_structured::cuboid(
                [w.parse()?, h.parse()?, d.parse()?],
                [x.parse()?, y.parse()?, z.parse()?],
            )?
        }
        "pyramid" => {
            let p = read_points(&fs::read_to_string(input)?, 3)?;
            rmesh_transition::pyramid(p.try_into().map_err(|_| "expected five XYZ points")?)?
        }
        "transition" => {
            let [a, b]: [f64; 2] = levels()?.try_into().map_err(|_| "expected seam,top")?;
            rmesh_transition::cap(&base(input)?, a, b)?
        }
        "extrude" => rmesh_extrude::layers(&base(input)?, &levels()?)?,
        "layers" => {
            let [h, g, n] = fields(opt.layer.as_deref().ok_or("missing --layer")?)?;
            rmesh_boundary::graded(&base(input)?, h.parse()?, g.parse()?, n.parse()?)?
        }
        "recombine" => {
            rmesh_recombine::merge(&simplex::<3>(&base(input)?)?, opt.quality.unwrap_or(0.4))?
        }
        "vtk" => read_hybrid_vtk(&fs::read_to_string(input)?)?,
        "msh2" | "msh3" => read_hybrid_msh(&fs::read(input)?, if cmd == "msh2" { 2 } else { 3 })?,
        _ => return Err(HELP.into()),
    };
    if opt.smooth > 0 {
        if m.cells().iter().all(|c| matches!(c, Cell::Triangle(_))) {
            return super::export(simplex::<3>(&m)?, out, opt);
        }
        if m.cells().iter().all(|c| matches!(c, Cell::Tetrahedron(_))) {
            return super::export(simplex::<4>(&m)?, out, opt);
        }
        return Err("smoothing only supports pure triangles or tetrahedra".into());
    }
    for _ in 0..opt.refine {
        let children: usize = m
            .cells()
            .iter()
            .map(|c| match c {
                Cell::Triangle(_) | Cell::Quadrangle(_) => 4,
                Cell::Pyramid(_) => 10,
                _ => 8,
            })
            .sum();
        if children > 2_000_000 {
            return Err("refinement exceeds two million cells".into());
        }
        m = rmesh_refine::hybrid(&m)?
    }
    let mut data = Vec::new();
    match Path::new(out).extension().and_then(|x| x.to_str()) {
        Some("msh") => hybrid_msh(&m, &mut data)?,
        Some("vtk") => hybrid_vtk(&m, &mut data)?,
        _ => return Err("expected .msh or .vtk".into()),
    }
    fs::write(out, data)?;
    if let Some(path) = opt.faces {
        let mut csv = Vec::new();
        hybrid_csv(&m, &mut csv)?;
        fs::write(path, csv)?
    }
    let r = m.report();
    let mut counts = [0; 6];
    for c in m.cells() {
        counts[c.gmsh() - 2] += 1
    }
    println!(
        "points={} cells={} boundary={} interior={} measure={} min_quality={:.6} tri/quad/tet/hex/prism/pyramid={counts:?}",
        m.points().len(),
        m.cells().len(),
        r.boundary_faces,
        r.interior_faces,
        r.total_measure,
        r.min_quality
    );
    Ok(())
}
fn simplex<const N: usize>(m: &HybridMesh) -> Result<rmesh_core::Mesh<N>> {
    let mut cells = Vec::new();
    for c in m.cells() {
        if !matches!(c, Cell::Triangle(_) | Cell::Tetrahedron(_)) {
            return Err("expected a pure simplex mesh".into());
        }
        cells.push(c.nodes().try_into()?);
    }
    Ok(rmesh_core::Mesh::new(m.points().to_vec(), cells)?)
}
