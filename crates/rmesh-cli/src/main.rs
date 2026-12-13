use rmesh_core::Mesh;
use rmesh_io::{face_csv, msh, read_points, vtk};
use std::{env, fs, path::Path, process::ExitCode};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
mod mixed;
mod volume;
use mixed::HELP;
#[derive(Default)]
struct Options {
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
        let v = args.next().ok_or(HELP)?;
        match key.as_str() {
            "--flip-target" if cmd == "cdt3" => opt.flip_target = Some(v.parse()?),
            "--flip-passes" if cmd == "cdt3" => opt.flip_passes = Some(v.parse()?),
            "--max-ratio" if cmd == "cdt3" => opt.max_ratio = Some(v.parse()?),
            "--max-volume" if cmd == "cdt3" => opt.max_volume = Some(v.parse()?),
            "--budget" if cmd == "cdt3" => opt.budget = Some(v.parse()?),
            "--local" if cmd == "cdt3" => opt.local = Some(v),
            "--refine" => opt.refine = v.parse()?,
            "--smooth" => opt.smooth = v.parse()?,
            "--faces" => opt.faces = Some(v),
            "--levels" if matches!(cmd.as_str(), "extrude" | "transition") => opt.levels = Some(v),
            "--layer" if cmd == "layers" => opt.layer = Some(v),
            "--quality" if cmd == "recombine" => opt.quality = Some(v.parse()?),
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
        "tet" => export(rmesh_delaunay::tetrahedralize(p)?, &output, opt),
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
