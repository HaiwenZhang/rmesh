use rmesh_cad::{inspect, sample, tessellate};
use std::{env, fs, io::Write, path::Path, process::ExitCode};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const HELP:&str="rmesh-cad sample block|cylinder output.step
rmesh-cad inspect input.step
rmesh-cad surface input.step output.obj [--chord MM] [--size MM]
rmesh-cad volume input.step output.msh [--chord MM] [--size MM] [--max-volume MM3] [--min-quality Q] [--flip-target Q] [--flip-passes N] [--max-volume-error FRACTION] [--budget N] [--faces output.csv]
One standalone solid. Coordinates in mm. Output paths must be new.";
fn positive(text: &str) -> Result<f64> {
    let v: f64 = text.parse()?;
    if !v.is_finite() || v <= 0. {
        return Err("expected a positive finite number".into());
    }
    Ok(v)
}
fn write(path: &str, data: &[u8]) -> Result<()> {
    let mut f = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(path)?;
    if let Err(e) = f.write_all(data).and_then(|_| f.sync_all()) {
        drop(f);
        let _ = fs::remove_file(path);
        return Err(e.into());
    }
    Ok(())
}
fn run() -> Result<()> {
    let mut args = env::args().skip(1);
    let cmd = args.next().ok_or(HELP)?;
    match cmd.as_str() {
        "--help" | "-h" => {
            println!("{HELP}");
            return Ok(());
        }
        "--version" => {
            println!(
                "rmesh-cad {} SolidCore c5a2d69c0feb71427bc110ec65b7d39cd4531b9b",
                env!("CARGO_PKG_VERSION")
            );
            return Ok(());
        }
        "inspect" | "surface" | "volume" | "sample" => {}
        _ => return Err(HELP.into()),
    }
    let input = args.next().ok_or(HELP)?;
    if cmd == "sample" {
        let out = args.next().ok_or(HELP)?;
        if args.next().is_some() || !out.ends_with(".step") {
            return Err(HELP.into());
        }
        return write(&out, sample(&input)?.as_bytes());
    }
    let model = inspect(&fs::read_to_string(input)?)?;
    if cmd == "inspect" {
        if args.next().is_some() {
            return Err(HELP.into());
        }
        println!(
            "solids={} failures={} assembly_records={}",
            model.parts.len(),
            model.errors.len(),
            model.instances
        );
        for part in &model.parts {
            let b = &part.solid.brep;
            println!(
                "item=#{} name={:?} mm_per_unit={} vertices={} edges={} faces={} shells={} bounds_mm={:?}",
                part.solid.item,
                part.solid.name,
                part.mm_per_unit,
                b.vertices.len(),
                b.edges.len(),
                b.faces.len(),
                b.shells.len(),
                part.bounds
            );
            if let Some(vol) = part.volume_mm3 {
                println!("cad_volume_mm3={vol}");
            }
            let loops = b.faces.iter().flat_map(|f| &f.loops);
            let uses: usize = loops
                .clone()
                .map(|l| match l {
                    solidcore_record::brep::Loop::Edges { edges } => edges.len(),
                    _ => 0,
                })
                .sum();
            println!(
                "loops={} edge_uses={uses} step_faces={:?}",
                loops.count(),
                part.solid.face_origin
            );
        }
        if !model.errors.is_empty() {
            return Err(model.errors.join(" | ").into());
        }
        return Ok(());
    }
    let part = model.single()?;
    let out = args.next().ok_or(HELP)?;
    let volume = cmd == "volume";
    if !out.ends_with(if volume { ".msh" } else { ".obj" }) {
        return Err(HELP.into());
    }
    let (mut chord, mut size, mut max, mut budget, mut csv) = (0.1, None, None, 256, None);
    let mut target = None;
    let mut max_error = None;
    let mut passes = 12usize;
    let mut floor = 1e-6;
    while let Some(k) = args.next() {
        let a = args.next().ok_or(HELP)?;
        match k.as_str() {
            "--chord" => chord = positive(&a)?,
            "--size" => size = Some(positive(&a)?),
            "--max-volume" if volume => max = Some(positive(&a)?),
            "--min-quality" if volume => {
                floor = positive(&a)?;
                if floor > 1. {
                    return Err("expected quality in (0,1]".into());
                }
            }
            "--flip-target" if volume => {
                let q = positive(&a)?;
                if q > 1. {
                    return Err("flip target must be <= 1".into());
                }
                target = Some(q)
            }
            "--max-volume-error" if volume => max_error = Some(positive(&a)?),
            "--flip-passes" if volume => passes = a.parse()?,
            "--budget" if volume => budget = a.parse()?,
            "--faces" if volume && a.ends_with(".csv") => csv = Some(a),
            _ => return Err(HELP.into()),
        }
    }
    if Path::new(&out).exists() || csv.as_ref().is_some_and(|p| Path::new(p).exists()) {
        return Err("output exists: choose a new path".into());
    }
    let skin = tessellate(part, chord, size)?;
    println!(
        "surface nodes={} triangles={} patches={} unshaped_faces={}",
        skin.points.len(),
        skin.triangles.len(),
        part.solid.brep.faces.len(),
        skin.unshaped
    );
    let plc = skin.surface()?;
    if !volume {
        return write(&out, skin.obj().as_bytes());
    }
    let mut v = match max {
        Some(limit) => rmesh_refine::adaptive::by_volume(&plc, budget, |_| limit)?,
        None => plc.generate(budget)?,
    };
    let before = rmesh_quality::inspect(&v.mesh)?;
    let goal = target.unwrap_or(floor).max(floor);
    if passes > 0 && before.min_quality < goal {
        let (m, stats) = rmesh_optimize::remove_slivers(&v.mesh, goal, passes, max)?;
        println!(
            "quality_before={:.6e} below_target={}->{} passes={} flips_23={} flips_32={} flips_44={}",
            before.min_quality,
            stats.before,
            stats.after,
            stats.passes,
            stats.two_three,
            stats.three_two,
            stats.four_four
        );
        v.mesh = m;
    }
    let r = rmesh_quality::inspect(&v.mesh)?;
    if let Some(vol) = part.volume_mm3 {
        if vol <= 0. {
            return Err("CAD body has no material volume".into());
        }
        println!(
            "cad_volume_mm3={} relative_volume_error={:.6e}",
            vol,
            (vol - r.total_measure).abs() / vol
        );
    }
    if let Some(max_error) = max_error {
        let cad = part
            .volume_mm3
            .ok_or("CAD volume unavailable for verification")?;
        let err = (cad - r.total_measure).abs() / cad;
        if !err.is_finite() || err > max_error {
            return Err(format!(
                "relative volume error {err:.6e} exceeds {max_error:.6e}; reduce --chord"
            )
            .into());
        }
    }
    if r.min_quality < floor {
        return Err(format!("minimum mean ratio {:.6e} below {floor:.6e}. Try a smaller --max-volume or another --size",r.min_quality).into());
    }
    let mut msh = Vec::new();
    rmesh_io::volume_msh(&v, &mut msh)?;
    let mut faces = Vec::new();
    if csv.is_some() {
        rmesh_io::volume_csv(&v, &mut faces)?;
    }
    write(&out, &msh)?;
    if let Some(path) = csv
        && let Err(e) = write(&path, &faces)
    {
        let _ = fs::remove_file(&out);
        return Err(e);
    }
    println!(
        "volume nodes={} tets={} boundary={} volume_mm3={} min_quality={:.6}",
        v.mesh.points().len(),
        v.mesh.cells().len(),
        r.boundary_faces,
        r.total_measure,
        r.min_quality
    );
    Ok(())
}
fn main() -> ExitCode {
    let result = std::thread::Builder::new()
        .stack_size(32 * 1024 * 1024)
        .spawn(|| run().map_err(|e| e.to_string()));
    match result {
        Ok(h) => match h.join() {
            Ok(Ok(())) => return ExitCode::SUCCESS,
            Ok(Err(e)) => eprintln!("error: {e}"),
            Err(_) => eprintln!("CAD worker panicked"),
        },
        Err(e) => eprintln!("worker: {e}"),
    }
    ExitCode::FAILURE
}
