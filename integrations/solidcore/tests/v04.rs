use rmesh_io::model::Model;
use std::process::Command;
#[test]
fn rigid_instances_and_export_guards() {
    let dir = std::env::temp_dir().join(format!("rmesh-mapped-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let output = dir.join("assembly.msh");
    let input = dir.join("input.step");
    let src = include_str!("../examples/mapped.step");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_rmesh-cad"))
            .arg("assembly")
            .arg(&input)
            .arg(&output)
            .arg("--binary")
            .output()
            .unwrap()
    };
    std::fs::write(&input, src.replace("#154,1.,$", "#154,2.,$")).unwrap();
    assert!(!run().status.success());
    assert!(!output.exists());
    std::fs::write(&input, src).unwrap();
    let result = run();
    assert!(result.status.success(), "{:?}", result);
    let bytes = std::fs::read(&output).unwrap();
    assert!(bytes.starts_with(b"$MeshFormat\n4.1 1 8"));
    let m = Model::decode41(&bytes).unwrap();
    assert_eq!(m.entities.keys().filter(|k| k.0 == 3).count(), 2);
    assert_eq!(m.nodes.values().map(|n| n.xyz[0]).fold(0., f64::max), 25.);
    let volume: f64 = m
        .elements
        .values()
        .filter(|e| e.kind == 4)
        .map(|e| {
            let p: Vec<_> = e.nodes.iter().map(|id| m.nodes[id].xyz).collect();
            let v = rmesh_geometry::signed_measure(&p).unwrap();
            assert!(v > 0.);
            v
        })
        .sum();
    assert!((volume - 12000.).abs() < 1e-8);
    let rejected = dir.join("bad.msh");
    let result = Command::new(env!("CARGO_BIN_EXE_rmesh-cad"))
        .args(["volume", "tests/fixtures/block.step"])
        .arg(&rejected)
        .args(["--min-dihedral", "80"])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(
        String::from_utf8_lossy(&result.stderr).contains("angular margin"),
        "{result:?}"
    );
    assert!(!rejected.exists());
    std::fs::remove_file(input).unwrap();
    std::fs::remove_file(output).unwrap();
    std::fs::remove_dir(dir).unwrap();
}
