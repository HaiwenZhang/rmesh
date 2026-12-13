use super::{Options, Result};
use rmesh_hybrid::{Cell, HybridMesh};
use rmesh_io::{hybrid_csv, hybrid_msh, hybrid_vtk, read_hybrid_msh, read_hybrid_vtk, read_points};
use std::{fs, path::Path};
pub const HELP: &str = "rmesh MODE INPUT OUTPUT [--refine N] [--faces out.csv]
  msh41|order2 input.msh       2.2 [--dim 2|3] or 4.1 to 4.1 [--binary]
  split|coarsen input.msh      --zone X,Y,Z,R [--dim 2|3] [split: --max-measure V --budget N]
  rings rings.txt              blank-line separated XY rings (even-odd)
  normal surface.obj           --layer SIGNED_FIRST,GROWTH,COUNT [--patch ID] [--fit-layers MIN_FRACTION] [--obstacle closed.obj] [--fill-core]
  hexify surface.obj|tet.msh   [--directions xyzuvw.txt]
  cdt3 surface.obj|.ply|.stl   [--preserve-faces] [--relax-delaunay DEG] [--dihedral DEG] [--angle-budget N] [--min-dihedral DEG] [--max-volume V] [--max-ratio R] [--flip-target Q] [--flip-passes N] [--local x,y,z,r,V] [--budget N]
  tri|polygon|tet points.txt    XY points, XY ring or XYZ points (convex hull, tet: --morton)
  quad W,H,NX,NY                structured rectangle
  hex W,H,D,NX,NY,NZ            structured box
  recombine ring.txt|in.msh     pair triangles [--quality 0.4]
  fieldhex ring.txt|tri.msh     --levels 0,0.5,1 --cross field.txt [--quality Q]
  extrude base.msh              --levels 0,0.5,1
  layers base.msh               --layer FIRST,GROWTH,COUNT
  transition quads.msh          --levels SEAM,TOP
  pyramid points.txt            four base points followed by apex
  msh2|msh3 in.msh              read MSH 2.2 or 4.1
  vtk in.vtk                    read legacy ASCII
OUTPUT: .msh or .vtk. --smooth N only for simplices.";
fn base(path: &str) -> Result<HybridMesh> {
    if path.ends_with(".vtk") {
        return Ok(read_hybrid_vtk(&fs::read_to_string(path)?)?);
    }
    if path.ends_with(".msh") {
        let model = rmesh_io::model::Model::load(&fs::read(path)?, 2)?;
        model.editable()?;
        return Ok(model.linear(2)?);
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
    let mut tagged = None;
    if matches!(cmd, "msh2" | "msh3") {
        let bytes = fs::read(input)?;
        if bytes.starts_with(b"$MeshFormat\n4.1") || bytes.starts_with(b"$MeshFormat\r\n4.1") {
            let m = rmesh_io::model::Model::load(&bytes, 3)?;
            if opt.refine != 0 || opt.smooth != 0 {
                return Err("use split/coarsen to retain 4.1 entities".into());
            }
            let dim = if cmd == "msh2" { 2 } else { 3 };
            if m.elements.values().map(|e| e.entity.0).max() != Some(dim) {
                return Err("dimension mismatch".into());
            }
            let mut buf = vec![];
            if out.ends_with(".msh") {
                m.write41(&mut buf)?
            } else if out.ends_with(".vtk") {
                m.editable()?;
                hybrid_vtk(&m.linear(dim)?, &mut buf)?;
                eprintln!("warning: VTK is geometry-only")
            } else {
                return Err(HELP.into());
            }
            if let Some(path) = opt.faces {
                let mut b = Vec::new();
                hybrid_csv(&m.linear(dim)?, &mut b)?;
                fs::write(path, b)?
            }
            fs::write(out, buf)?;
            return Ok(());
        }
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
        "normal" => {
            let [h, g, n] = fields(opt.layer.as_deref().ok_or("missing --layer")?)?;
            if opt.refine != 0 || opt.smooth != 0 {
                return Err("normal layers: control the layer count with --layer".into());
            }
            let sheet = rmesh_io::load_sheet(input)?;
            let (p, t) = sheet.selected(opt.patch)?;
            let groups: Vec<_> = sheet
                .faces
                .iter()
                .filter_map(|&(_, id)| opt.patch.is_none_or(|k| k == id).then_some(id))
                .collect();
            let (height, growth, count) = (h.parse()?, g.parse()?, n.parse()?);
            if opt.core && (height >= 0. || opt.obstacle.is_some()) {
                return Err("core needs inward extrusion without obstacles".into());
            }
            let m = if opt.fit_layers.is_some() || opt.obstacle.is_some() {
                let limit = opt.fit_layers.unwrap_or(1.);
                let fit = if let Some(path) = opt.obstacle.as_deref() {
                    let other = rmesh_io::load_surface(path)?;
                    rmesh_boundary::fit_against(&p, t, height, growth, count, limit, &other)?
                } else {
                    rmesh_boundary::fit_patch(&p, t, height, growth, count, limit)?
                };
                println!(
                    "shortened_columns={} minimum_fraction={:.8}",
                    fit.fractions.iter().filter(|&&x| x < 1.).count(),
                    fit.fractions.iter().copied().fold(1., f64::min)
                );
                fit.mesh
            } else {
                rmesh_boundary::normal_patch(&p, t, height, growth, count)?
            };
            let m = if opt.core {
                rmesh_boundary::fill_core(&m, p.len(), 1)?
            } else {
                m
            };
            tagged = Some(rmesh_io::model::Model::wall(&m, &groups, p.len())?);
            m
        }
        "hexify" => {
            let data = if input.ends_with(".msh") {
                fs::read(input)?
            } else {
                let v = rmesh_io::load_surface(input)?.generate(opt.budget.unwrap_or(256))?;
                let mut bytes = Vec::new();
                rmesh_io::volume_msh(&v, &mut bytes)?;
                bytes
            };
            let mut samples = vec![];
            if let Some(path) = &opt.cross {
                for line in fs::read_to_string(path)?.lines() {
                    let values: Vec<_> = line
                        .split('#')
                        .next()
                        .unwrap_or("")
                        .split_whitespace()
                        .map(str::parse::<f64>)
                        .collect::<std::result::Result<_, _>>()?;
                    if values.is_empty() {
                        continue;
                    }
                    let [x, y, z, u, v, w] = values[..] else {
                        return Err("expected x y z u v w".into());
                    };
                    samples.push(([x, y, z], [u, v, w]));
                }
                if samples.is_empty() {
                    return Err("empty direction field".into());
                }
            }
            let model = rmesh_io::model::Model::load(&data, 3)?.hexify_field(&samples)?;
            let geometry = model.linear(3)?;
            if opt.refine != 0 || opt.smooth != 0 {
                return Err(
                    "hexify preserves tags; run additional geometric processing separately".into(),
                );
            }
            tagged = Some(model);
            geometry
        }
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
        "fieldhex" => {
            let samples = read_points(
                &fs::read_to_string(opt.cross.as_deref().ok_or("missing --cross")?)?,
                3,
            )?;
            let tri = simplex::<3>(&base(input)?)?;
            let quads = rmesh_recombine::cross_quads(&tri, opt.quality.unwrap_or(0.35), &samples)?;
            rmesh_extrude::layers(&quads, &levels()?)?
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
        Some("msh") => {
            if let Some(model) = tagged {
                model.write41(&mut data)?
            } else {
                hybrid_msh(&m, &mut data)?
            }
        }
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

pub fn convert(cmd: &str, input: &str, out: &str, opt: Options) -> Result<()> {
    use rmesh_io::model::Model;
    if opt.refine > 0 || opt.smooth > 0 || opt.faces.is_some() || !out.ends_with(".msh") {
        return Err("expected .msh output without refinement, smoothing or CSV".into());
    }
    let data = fs::read(input)?;
    let mut model = Model::load(&data, opt.dim.unwrap_or(3))?;
    if cmd == "order2" {
        model = model.quadratic()?.0;
    }
    if matches!(cmd, "split" | "coarsen") {
        let [x, y, z, r] = fields(opt.zone.as_deref().ok_or("missing --zone x,y,z,r")?)?;
        let center = [x.parse()?, y.parse()?, z.parse()?];
        let (m, n) = if cmd == "split" {
            if let Some(limit) = opt.measure {
                model.refine_to(center, r.parse()?, limit, opt.budget.unwrap_or(10000))?
            } else if opt.budget.is_some() {
                return Err("split --budget needs --max-measure".into());
            } else {
                model.local_split(center, r.parse()?)?
            }
        } else {
            model.local_coarsen(center, r.parse()?)?
        };
        println!("changed_stars={n}");
        model = m;
    }
    let mut buf = Vec::new();
    model.encode41(&mut buf, opt.binary)?;
    fs::write(out, buf)?;
    println!(
        "MSH4.1 nodes={} elements={} groups={}",
        model.nodes.len(),
        model.elements.len(),
        model.names.len()
    );
    Ok(())
}
