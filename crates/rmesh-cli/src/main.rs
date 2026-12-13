use rmesh_core::Mesh;
use rmesh_io::{face_csv, msh, read_points, vtk};
use std::{env, fs, path::Path, process::ExitCode};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
mod mixed;
mod volume;
use mixed::HELP;
#[derive(Default)]
struct Options {
    obstacle: Option<String>,
    core: bool,
    cross: Option<String>,
    morton: bool,
    binary: bool,
    patch: Option<u32>,
    fit_layers: Option<f64>,
    relax: Option<f64>,
    angle_floor: Option<f64>,
    angle_budget: Option<usize>,
    dim: Option<usize>,
    zone: Option<String>,
    measure: Option<f64>,
    strict: bool,
    angle: Option<f64>,
    max_volume: Option<f64>,
    max_ratio: Option<f64>,
    flip_target: Option<f64>,
    flip_passes: Option<usize>,
    budget: Option<usize>,
    local: Option<String>,
    refine: usize,
    smooth: usize,
    faces: Option<String>,
    levels: Option<String>,
    layer: Option<String>,
    quality: Option<f64>,
}
fn export<const N: usize>(mut m: Mesh<N>, out: &str, opt: Options) -> Result<()> {
    if opt.refine > 0 || opt.smooth > 0 {
        rmesh_quality::inspect(&m)?;
    }
    for _ in 0..opt.refine {
        if m.cells().len() > 2_000_000 / (1 << (N - 1)) {
            return Err("refinement exceeds two million cells".into());
        }
        m = rmesh_refine::uniform(&m)?;
    }
    for _ in 0..opt.smooth {
        m = rmesh_optimize::smooth(&m)?
    }
    let r = rmesh_quality::inspect(&m)?;
    let mut data = Vec::new();
    match Path::new(out).extension().and_then(|s| s.to_str()) {
        Some("msh") => msh(&m, &mut data)?,
        Some("vtk") => vtk(&m, &mut data)?,
        _ => return Err("expected .msh or .vtk".into()),
    }
    fs::write(out, data)?;
    if let Some(file) = opt.faces {
        let mut data = Vec::new();
        face_csv(&m, &mut data)?;
        fs::write(file, data)?
    }
    println!(
        "points={} cells={} boundary={} interior={} measure={} min_quality={:.6}",
        m.points().len(),
        m.cells().len(),
        r.boundary_faces,
        r.interior_faces,
        r.total_measure,
        r.min_quality
    );
    Ok(())
}
fn run() -> Result<()> {
    let mut args = env::args().skip(1);
    let cmd = args.next().ok_or(HELP)?;
    if cmd == "--version" {
        println!("rmesh {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if cmd == "--help" || cmd == "-h" {
        println!("{HELP}");
        return Ok(());
    }
    let input = args.next().ok_or(HELP)?;
    let output = args.next().ok_or(HELP)?;
    let mut opt = Options::default();
    while let Some(key) = args.next() {
        if key == "--morton" && cmd == "tet" {
            opt.morton = true;
            continue;
        }
        if key == "--fill-core" && cmd == "normal" {
            opt.core = true;
            continue;
        }
        if key == "--preserve-faces" && cmd == "cdt3" {
            opt.strict = true;
            continue;
        }
        if key == "--binary" && matches!(cmd.as_str(), "msh41" | "split" | "coarsen" | "order2") {
            opt.binary = true;
            continue;
        }
        let v = args.next().ok_or(HELP)?;
        match key.as_str() {
            "--obstacle" if cmd == "normal" => opt.obstacle = Some(v),
            "--fit-layers" if cmd == "normal" => opt.fit_layers = Some(v.parse()?),
            "--relax-delaunay" if cmd == "cdt3" => opt.relax = Some(v.parse()?),
            "--min-dihedral" if cmd == "cdt3" => opt.angle_floor = Some(v.parse()?),
            "--angle-budget" if cmd == "cdt3" => opt.angle_budget = Some(v.parse()?),
            "--patch" if cmd == "normal" => opt.patch = Some(v.parse()?),
            "--dim" if matches!(cmd.as_str(), "msh41" | "order2" | "split" | "coarsen") => {
                opt.dim = Some(v.parse()?)
            }
            "--max-measure" if cmd == "split" => opt.measure = Some(v.parse()?),
            "--zone" if matches!(cmd.as_str(), "split" | "coarsen") => opt.zone = Some(v),
            "--dihedral" if cmd == "cdt3" => opt.angle = Some(v.parse()?),
            "--flip-target" if cmd == "cdt3" => opt.flip_target = Some(v.parse()?),
            "--flip-passes" if cmd == "cdt3" => opt.flip_passes = Some(v.parse()?),
            "--max-ratio" if cmd == "cdt3" => opt.max_ratio = Some(v.parse()?),
            "--max-volume" if cmd == "cdt3" => opt.max_volume = Some(v.parse()?),
            "--budget" if matches!(cmd.as_str(), "cdt3" | "rings" | "hexify" | "split") => {
                opt.budget = Some(v.parse()?)
            }
            "--local" if cmd == "cdt3" => opt.local = Some(v),
            "--refine" => opt.refine = v.parse()?,
            "--smooth" => opt.smooth = v.parse()?,
            "--faces" => opt.faces = Some(v),
            "--levels" if matches!(cmd.as_str(), "extrude" | "transition" | "fieldhex") => {
                opt.levels = Some(v)
            }
            "--layer" if matches!(cmd.as_str(), "layers" | "normal") => opt.layer = Some(v),
            "--directions" if cmd == "hexify" => opt.cross = Some(v),
            "--cross" if cmd == "fieldhex" => opt.cross = Some(v),
            "--quality" if matches!(cmd.as_str(), "fieldhex" | "recombine") => {
                opt.quality = Some(v.parse()?)
            }
            _ => return Err(HELP.into()),
        }
    }
    let same = |a: &str, b: &str| {
        a == b || matches!((fs::canonicalize(a),fs::canonicalize(b)),(Ok(a),Ok(b)) if a==b)
    };
    if same(&input, &output)
        || opt
            .faces
            .as_ref()
            .is_some_and(|f| same(f, &input) || same(f, &output) || !f.ends_with(".csv"))
    {
        return Err("use distinct paths and a .csv face file".into());
    }
    if matches!(cmd.as_str(), "msh41" | "order2" | "split" | "coarsen") {
        return mixed::convert(&cmd, &input, &output, opt);
    }
    if cmd == "rings" {
        let mut rings = Vec::new();
        let mut cur = Vec::new();
        for line in fs::read_to_string(input)?.lines() {
            if line.trim().is_empty() {
                if !cur.is_empty() {
                    rings.push(std::mem::take(&mut cur))
                }
            } else {
                cur.extend(read_points(line, 2)?)
            }
        }
        if !cur.is_empty() {
            rings.push(cur)
        }
        return export(
            rmesh_cdt::rings(&rings, opt.budget.unwrap_or(256))?,
            &output,
            opt,
        );
    }
    if cmd == "cdt3" {
        return volume::run(&input, &output, opt);
    }
    if !matches!(cmd.as_str(), "tri" | "tet" | "polygon") {
        return mixed::run(&cmd, &input, &output, opt);
    }
    let p = read_points(
        &fs::read_to_string(input)?,
        if cmd == "tet" { 3 } else { 2 },
    )?;
    match cmd.as_str() {
        "tri" => export(rmesh_delaunay::triangulate(p)?, &output, opt),
        "polygon" => export(rmesh_cdt::polygon(p)?, &output, opt),
        "tet" => export(
            if opt.morton {
                rmesh_delaunay::tetrahedralize_morton(p)?
            } else {
                rmesh_delaunay::tetrahedralize(p)?
            },
            &output,
            opt,
        ),
        _ => Err(HELP.into()),
    }
}
fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
