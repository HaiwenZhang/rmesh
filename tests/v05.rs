use rmesh_cdt::volume::Surface;
use rmesh_io::{
    model::Model,
    read_surface,
    wire::{Association, Field, Periodic},
};
fn verify(s: &Surface, budget: usize, expected: f64) {
    let v = s.preserve_facets(budget).unwrap();
    assert_eq!(&v.markers, s.markers());
    assert!(v.mesh.points().len() <= s.points().len() + budget);
    assert!((rmesh_quality::inspect(&v.mesh).unwrap().total_measure - expected).abs() < 1e-8);
    for f in rmesh_topology::facets(&v.mesh).unwrap() {
        if let Some(j) = f.neighbour {
            let [a, b, c, d] = v.mesh.vertices(&v.mesh.cells()[f.owner]);
            for p in v.mesh.vertices(&v.mesh.cells()[j]) {
                assert!(rmesh_predicates::insphere(a, b, c, d, p) <= 0.);
            }
        }
    }
}
#[test]
fn local_patch_preserves_large_shell() {
    let s = read_surface(include_str!("../examples/fixed-grid.obj")).unwrap();
    assert!(s.generate(0).is_err());
    verify(&s, 0, 125.);
}
#[test]
fn disconnected_concave_budget() {
    let s = read_surface(include_str!("../examples/concave.obj")).unwrap();
    let mut pts = vec![];
    let mut faces = vec![];
    for i in 0..6 {
        let off = pts.len();
        pts.extend(
            s.points()
                .iter()
                .map(|p| [p[0] + 4. * i as f64, p[1], p[2]]),
        );
        faces.extend(s.markers().iter().map(|(&t, &id)| (t.map(|j| j + off), id)));
    }
    let all = Surface::new(pts, faces).unwrap();
    assert!(all.preserve_facets(5).is_err());
    verify(&all, 6, 18.);
}
#[test]
fn fit_respects_minimum() {
    let s = read_surface(include_str!("../examples/box.obj")).unwrap();
    let fit = |h, f| {
        rmesh_boundary::fit_patch(
            s.points(),
            s.markers().keys().copied().collect(),
            h,
            1.,
            3,
            f,
        )
    };
    assert!(fit(-0.4, 1.).is_err());
    assert_eq!(fit(-0.02, 0.1).unwrap().fractions, vec![1.; 8]);
    let out = fit(-0.4, 0.1).unwrap();
    assert!(out.fractions.iter().all(|x| (0.1..1.).contains(x)));
    assert_eq!(out.mesh.cells().len(), 36);
}
#[test]
fn fields_and_periodicity() {
    let mut m = Model::from_22(include_bytes!("../examples/generated/cavity.msh"), 3).unwrap();
    let mut surfaces = m.entities.keys().filter(|k| k.0 == 2).map(|k| k.1);
    let mut nodes = m.nodes.keys().copied();
    let n = nodes.next().unwrap();
    m.extras.periodic.push(Periodic {
        dim: 2,
        slave: surfaces.next().unwrap(),
        master: surfaces.next().unwrap(),
        affine: vec![],
        pairs: vec![(n, nodes.next().unwrap())],
    });
    let (&e, el) = m.elements.first_key_value().unwrap();
    for (association, id, count) in [
        (Association::Node, n, 1),
        (Association::Element, e, 1),
        (Association::ElementNode, e, el.nodes.len()),
    ] {
        m.extras.fields.push(Field {
            association,
            strings: vec![format!("value {association:?}")],
            reals: vec![1.25],
            integers: vec![3, 3, 1],
            values: [(id, vec![0.125; count * 3])].into(),
        });
    }
    assert!(m.quadratic().is_err());
    assert!(m.editable().is_err());
    for binary in [false, true] {
        let mut data = vec![];
        m.encode41(&mut data, binary).unwrap();
        assert_eq!(Model::decode41(&data).unwrap(), m);
        assert!(Model::decode41(&data[..data.len() - 8]).is_err());
    }
    m.extras.periodic[0].pairs[0].0 = usize::MAX;
    assert!(m.encode41(vec![], true).is_err());
}
