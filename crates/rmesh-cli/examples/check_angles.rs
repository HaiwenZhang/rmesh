use rmesh_optimize::*;
use rmesh_quality::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let bytes = std::fs::read(
        std::env::args_os()
            .nth(1)
            .unwrap_or_else(|| "integrations/solidcore/examples/cylinder-repaired.msh".into()),
    )?;
    let mut m = rmesh_io::read_msh::<4>(&bytes)?;
    let q = inspect(&m)?.min_quality;
    for _ in 0..4 {
        let n = m.points().len();
        m = repair_angles_with(&m, 8., 100, |_, v| v <= 4.)?;
        let (next, s) = improve_dihedrals(&m, 8., 12, |x, v| {
            v <= 4. && mean_ratio(&x).is_ok_and(|r| r >= q)
        })?;
        println!(
            "+{} {} -> {} {:?} minq {}",
            m.points().len() - n,
            s.before,
            s.after,
            angle_range(&next)?,
            inspect(&next)?.min_quality
        );
        m = next;
        if s.after == 0 || m.points().len() == n {
            break;
        }
    }
    Ok(())
}
