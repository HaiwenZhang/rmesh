use rmesh_geometry::{area_vector, distance2, signed_measure};
fn worker(f: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(32 << 20)
        .spawn(f)
        .unwrap()
        .join()
        .unwrap()
}
const CONTACT: &str = include_str!("../examples/partial.step");
#[test]
fn partial_contact() {
    worker(|| {
        let m = rmesh_cad::assembly::mesh(CONTACT, 0.1, None, 256).unwrap();
        let mut area = 0.;
        let mut volumes = [0.; 2];
        for e in m.elements.values() {
            let p: Vec<_> = e.nodes.iter().map(|i| m.nodes[i].xyz).collect();
            if e.kind == 4 {
                let v = signed_measure(&p).unwrap();
                assert!(v > 0.);
                volumes[e.entity.1 - 1] += v;
            } else if e.kind == 2 && m.entities[&e.entity].groups.len() == 2 {
                assert!(p.iter().all(|q| q[0] == 10. && q[1] >= 5. && q[1] <= 20.));
                area += distance2(area_vector(&p).unwrap(), [0.; 3]).sqrt();
            }
        }
        assert!((area - 450.).abs() < 1e-8);
        assert!(volumes.iter().all(|v| (v - 6000.).abs() < 1e-8));
        assert!(rmesh_cad::assembly::mesh(CONTACT, 0.1, None, 0).is_err());
        assert!(
            rmesh_cad::assembly::mesh(
                &CONTACT.replace("(10.,5.,0.)", "(9.,5.,0.)"),
                0.1,
                None,
                256
            )
            .is_err()
        );
    })
}
#[test]
fn many_instances() {
    worker(|| {
        use std::fmt::Write;
        let mut step = CONTACT.split("#154=").next().unwrap().to_string();
        let mut ids = vec![];
        for i in 0..1000 {
            let k = 200 + 3 * i;
            writeln!(step, "#{k}=CARTESIAN_POINT('',({}.,0.,0.));", i * 15).unwrap();
            writeln!(
                step,
                "#{}=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#{k},1.,$);",
                k + 1
            )
            .unwrap();
            writeln!(step, "#{}=MAPPED_ITEM('part',#153,#{});", k + 2, k + 1).unwrap();
            ids.push(format!("#{}", k + 2));
        }
        writeln!(
            step,
            "#4000=SHAPE_REPRESENTATION('array',({}),#136);",
            ids.join(",")
        )
        .unwrap();
        step.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
        let time = std::time::Instant::now();
        let m = rmesh_cad::assembly::mesh(&step, 0.1, None, 3000).unwrap();
        let count = m.elements.values().filter(|e| e.kind == 4).count();
        println!(
            "1000 instances, {} nodes, {count} tets in {:?}",
            m.nodes.len(),
            time.elapsed()
        );
        assert_eq!(m.names.keys().filter(|k| k.0 == 3).count(), 1000);
        assert!(m.entities.values().all(|e| e.groups.len() == 1));
        let total: f64 = m
            .elements
            .values()
            .filter(|e| e.kind == 4)
            .map(|e| {
                signed_measure(&e.nodes.iter().map(|id| m.nodes[id].xyz).collect::<Vec<_>>())
                    .unwrap()
            })
            .sum();
        assert!((total - 6000000.).abs() < 1e-6);
    })
}
