use rmesh_geometry::{centroid, sub};
use rmesh_hybrid::{Cell::*, HybridMesh, vector};
use rmesh_io::{hybrid_msh, hybrid_vtk, read_hybrid_msh, read_hybrid_vtk};
use rmesh_structured::{cuboid, rectangle};
fn close(x: f64, y: f64) {
    assert!((x - y).abs() < 1e-10, "{x} != {y}")
}
fn base() -> HybridMesh {
    HybridMesh::new(
        vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [2., 0.5, 0.],
        ],
        vec![Quadrangle([0, 1, 2, 3]), Triangle([1, 4, 2])],
    )
    .unwrap()
}
fn all_volumes() -> HybridMesh {
    let block = rmesh_extrude::layers(&base(), &[0., 1.]).unwrap();
    let mut p = block.points().to_vec();
    let mut c = block.cells().to_vec();
    p.extend([[0.5, 0.5, 2.], [0.5, -0.5, 1.5]]);
    c.push(Pyramid([5, 6, 7, 8, 10]));
    c.push(Tetrahedron([5, 6, 10, 11]));
    HybridMesh::new(p, c).unwrap()
}
fn check_flux(m: &HybridMesh) {
    let mut closure = vec![[0.; 3]; m.cells().len()];
    for f in m.faces() {
        let p: Vec<_> = f.nodes.iter().map(|&i| m.points()[i]).collect();
        let s = vector(&p).unwrap();
        let mid = centroid(&p).unwrap();
        for (i, sign) in [(Some(f.owner), 1.), (f.neighbour, -1.)] {
            if let Some(i) = i {
                let vertices: Vec<_> = m.cells()[i]
                    .nodes()
                    .iter()
                    .map(|&j| m.points()[j])
                    .collect();
                let d = sub(mid, centroid(&vertices).unwrap());
                assert!((0..3).map(|j| sign * d[j] * s[j]).sum::<f64>() > 0.);
                for (v, x) in closure[i].iter_mut().zip(s) {
                    *v += sign * x
                }
            }
        }
    }
    for x in closure.into_iter().flatten() {
        close(x, 0.)
    }
}
fn round(m: &HybridMesh) {
    let mut gm = vec![];
    let mut vtk = vec![];
    hybrid_msh(m, &mut gm).unwrap();
    hybrid_vtk(m, &mut vtk).unwrap();
    for result in [
        read_hybrid_msh(&gm, m.dim()).unwrap(),
        read_hybrid_vtk(std::str::from_utf8(&vtk).unwrap()).unwrap(),
    ] {
        assert_eq!(result.points(), m.points());
        assert_eq!(result.cells(), m.cells());
    }
}
#[test]
fn all_six_roundtrip() {
    round(&base());
    round(&all_volumes())
}
#[test]
fn all_four_volume_types_refine_together() {
    let mut m = all_volumes();
    assert_eq!(m.report().interior_faces, 3);
    let volume = m.report().total_measure;
    check_flux(&m);
    for _ in 0..2 {
        let b = m.report().boundary_faces;
        m = rmesh_refine::hybrid(&m).unwrap();
        assert_eq!(m.report().boundary_faces, 4 * b);
        close(m.report().total_measure, volume);
        check_flux(&m);
        round(&m)
    }
}
#[test]
fn six_element_reference_measures() {
    let m = all_volumes();
    let q = m.metrics();
    close(q[0].measure, 1.);
    close(q[0].quality, 1.);
    close(q[1].measure, 0.5);
    close(q[2].measure, 1. / 3.);
    close(q[3].measure, 0.125);
    let s = base();
    close(s.metrics()[0].measure, 1.);
    close(s.metrics()[1].measure, 0.5);
    assert!(q.iter().all(|x| x.quality > 0. && x.quality <= 1.))
}
#[test]
fn graded_prism_hex_interface() {
    let m = rmesh_boundary::graded(&base(), 0.1, 2., 3).unwrap();
    close(m.report().total_measure, 1.05);
    assert_eq!(m.cells().len(), 6);
    assert_eq!(m.report().interior_faces, 7);
    check_flux(&m);
}
#[test]
fn grid_sizes_and_quality() {
    let m = cuboid([2., 3., 4.], [2, 3, 4]).unwrap();
    close(m.report().total_measure, 24.);
    close(m.report().min_quality, 1.);
    assert_eq!(m.report().boundary_faces, 52);
    let q = rectangle([2., 3.], [2, 3]).unwrap();
    close(q.report().min_quality, 1.);
    close(rmesh_refine::hybrid(&q).unwrap().report().total_measure, 6.);
}
#[test]
fn cap_matches_across_columns() {
    let base = rectangle([2., 1.], [2, 1]).unwrap();
    let m = rmesh_transition::cap(&base, 1., 2.).unwrap();
    assert_eq!(m.cells().len(), 24);
    assert_eq!(m.report().boundary_faces, 24);
    close(m.report().total_measure, 4.);
    check_flux(&m);
    let r = rmesh_refine::hybrid(&m).unwrap();
    assert_eq!(r.cells().len(), 196);
    assert_eq!(r.report().boundary_faces, 96);
    check_flux(&r);
}
#[test]
fn pentagon_recombines_to_mixed_pair() {
    let p = rmesh_io::read_points(include_str!("../examples/pentagon.txt"), 2).unwrap();
    let t = rmesh_cdt::polygon(p).unwrap();
    let q = rmesh_recombine::merge(&t, 0.4).unwrap();
    assert_eq!(q.cells().len(), 2);
    assert!(q.cells().iter().any(|c| matches!(c, Quadrangle(_))));
    close(q.report().total_measure, 1.25);
    let s = rmesh_refine::hybrid(&q).unwrap();
    assert_eq!(s.report().boundary_faces, 10);
    check_flux(&s);
}
#[test]
fn reject_bad_layers_and_dimensions() {
    assert!(rmesh_boundary::graded(&base(), 0.1, 0., 3).is_err());
    assert!(rmesh_extrude::layers(&base(), &[0., 1., 1.]).is_err());
    assert!(rmesh_transition::cap(&base(), 1., 2.).is_err());
    assert!(rectangle([1., 1.], [0, 2]).is_err());
    assert!(cuboid([1., 1., 1.], [usize::MAX, 2, 3]).is_err());
}
#[test]
fn reject_nonconforming_half_quad() {
    let m = cuboid([1.; 3], [1; 3]).unwrap();
    let mut p = m.points().to_vec();
    p.push([0.5, 0.5, 2.]);
    assert!(HybridMesh::new(p, vec![m.cells()[0], Tetrahedron([4, 5, 7, 8])]).is_err());
}
#[test]
fn reject_warped_or_inverted() {
    let m = cuboid([1.; 3], [1; 3]).unwrap();
    let mut p = m.points().to_vec();
    p[7][2] = 1.2;
    assert!(HybridMesh::new(p, m.cells().to_vec()).is_err());
    assert!(HybridMesh::new(base().points().to_vec(), vec![Quadrangle([3, 2, 1, 0])]).is_err());
    assert!(
        rmesh_transition::pyramid([
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [0., 0., -1.]
        ])
        .is_err()
    );
}
#[test]
fn invalid_vtk_and_gmsh_rejected() {
    let mut b = vec![];
    hybrid_vtk(&base(), &mut b).unwrap();
    let s = String::from_utf8(b).unwrap();
    assert!(read_hybrid_vtk(&s.replace("CELL_TYPES 2", "CELL_TYPES 3")).is_err());
    let mut b = vec![];
    hybrid_msh(&all_volumes(), &mut b).unwrap();
    assert!(read_hybrid_msh(&b, 2).is_err());
}
#[test]
fn cli_mixed_pipeline() {
    let dir = std::env::temp_dir().join(format!("hybrid-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let run = |args: &[&str]| {
        let r = std::process::Command::new(env!("CARGO_BIN_EXE_rmesh"))
            .current_dir(&dir)
            .args(args)
            .output()
            .unwrap();
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr))
    };
    run(&["quad", "2,1,2,1", "base.msh"]);
    run(&[
        "transition",
        "base.msh",
        "cap.vtk",
        "--levels",
        "1,2",
        "--faces",
        "cap.csv",
    ]);
    run(&["vtk", "cap.vtk", "volume.msh", "--refine", "1"]);
    let m = read_hybrid_msh(&std::fs::read(dir.join("volume.msh")).unwrap(), 3).unwrap();
    close(m.report().total_measure, 4.);
    for f in ["base.msh", "cap.vtk", "cap.csv", "volume.msh"] {
        std::fs::remove_file(dir.join(f)).unwrap()
    }
    std::fs::remove_dir(dir).unwrap();
}
