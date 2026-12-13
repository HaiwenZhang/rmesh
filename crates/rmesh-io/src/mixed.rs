use super::invalid;
use rmesh_hybrid::{Cell, HybridMesh, vector};
use std::io::{Result, Write};
pub(super) fn element(kind: usize, n: &[usize]) -> Result<Cell> {
    use Cell::*;
    Ok(match (kind, n) {
        (2, &[a, b, c]) => Triangle([a, b, c]),
        (3, &[a, b, c, d]) => Quadrangle([a, b, c, d]),
        (4, &[a, b, c, d]) => Tetrahedron([a, b, c, d]),
        (5, &[a, b, c, d, e, f, g, h]) => Hexahedron([a, b, c, d, e, f, g, h]),
        (6, &[a, b, c, d, e, f]) => Prism([a, b, c, d, e, f]),
        (7, &[a, b, c, d, e]) => Pyramid([a, b, c, d, e]),
        _ => return Err(invalid("unsupported connectivity")),
    })
}
pub fn hybrid_msh(m: &HybridMesh, mut w: impl Write) -> Result<()> {
    let d = m.dim();
    writeln!(
        w,
        "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n{} 1 \"boundary\"\n{d} 2 \"domain\"\n$EndPhysicalNames\n$Nodes\n{}",
        d - 1,
        m.points().len()
    )?;
    for (i, [x, y, z]) in m.points().iter().enumerate() {
        writeln!(w, "{} {x} {y} {z}", i + 1)?
    }
    writeln!(
        w,
        "$EndNodes\n$Elements\n{}",
        m.report().boundary_faces + m.cells().len()
    )?;
    let faces = m
        .faces()
        .iter()
        .filter(|f| f.neighbour.is_none())
        .map(|f| (f.nodes.len() - 1, 1, f.nodes.as_slice()));
    for (i, (kind, group, nodes)) in faces
        .chain(m.cells().iter().map(|c| (c.gmsh(), 2, c.nodes())))
        .enumerate()
    {
        write!(w, "{} {kind} 2 {group} {group}", i + 1)?;
        for v in nodes {
            write!(w, " {}", v + 1)?
        }
        writeln!(w)?;
    }
    writeln!(w, "$EndElements")
}
pub fn hybrid_csv(m: &HybridMesh, mut w: impl Write) -> Result<()> {
    writeln!(w, "owner,neighbour,nodes,sx,sy,sz")?;
    for f in m.faces() {
        let p: Vec<_> = f.nodes.iter().map(|&i| m.points()[i]).collect();
        let [x, y, z] = vector(&p).map_err(invalid)?;
        let nodes = f
            .nodes
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(" ");
        writeln!(
            w,
            "{},{},{nodes},{x},{y},{z}",
            f.owner,
            f.neighbour.map(|i| i.to_string()).unwrap_or_default()
        )?;
    }
    Ok(())
}
pub fn hybrid_vtk(m: &HybridMesh, mut w: impl Write) -> Result<()> {
    writeln!(
        w,
        "# vtk DataFile Version 3.0\nrmesh\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS {} double",
        m.points().len()
    )?;
    for [x, y, z] in m.points() {
        writeln!(w, "{x} {y} {z}")?
    }
    let n = m.cells().len();
    let len: usize = m.cells().iter().map(|c| 1 + c.nodes().len()).sum();
    writeln!(w, "CELLS {n} {len}")?;
    for c in m.cells() {
        write!(w, "{}", c.nodes().len())?;
        for i in c.nodes() {
            write!(w, " {i}")?
        }
        writeln!(w)?;
    }
    writeln!(w, "CELL_TYPES {n}")?;
    for c in m.cells() {
        writeln!(w, "{}", c.vtk())?
    }
    writeln!(
        w,
        "CELL_DATA {n}\nSCALARS quality double 1\nLOOKUP_TABLE default"
    )?;
    for q in m.metrics() {
        writeln!(w, "{}", q.quality)?
    }
    Ok(())
}
/// Legacy ASCII unstructured grid, linear cells only. Field data is ignored.
pub fn read_hybrid_vtk(text: &str) -> Result<HybridMesh> {
    let mut lines = text.lines();
    if !lines
        .next()
        .is_some_and(|s| s.starts_with("# vtk DataFile Version"))
    {
        return Err(invalid("invalid VTK header"));
    }
    lines.next();
    let mut words = lines.flat_map(str::split_whitespace);
    let mut word = || words.next().ok_or_else(|| invalid("truncated VTK"));
    fn num(s: &str) -> Result<usize> {
        s.parse().map_err(|_| invalid("invalid VTK integer"))
    }
    for token in ["ASCII", "DATASET", "UNSTRUCTURED_GRID", "POINTS"] {
        if word()? != token {
            return Err(invalid("expected ASCII unstructured grid"));
        }
    }
    let n = num(word()?)?;
    if !matches!(word()?, "float" | "double") {
        return Err(invalid("bad VTK coordinate type"));
    }
    let mut p = Vec::new();
    for _ in 0..n {
        let mut v = [0.; 3];
        for x in &mut v {
            *x = word()?.parse().map_err(|_| invalid("bad coordinate"))?
        }
        p.push(v);
    }
    if word()? != "CELLS" {
        return Err(invalid("missing CELLS"));
    }
    let count = num(word()?)?;
    let len = num(word()?)?;
    let mut nodes = Vec::new();
    let mut used = 0;
    for _ in 0..count {
        let k = num(word()?)?;
        if !(3..=8).contains(&k) {
            return Err(invalid("bad cell size"));
        }
        let mut ids = Vec::new();
        for _ in 0..k {
            ids.push(num(word()?)?)
        }
        nodes.push(ids);
        used += k + 1;
    }
    if len != used || word()? != "CELL_TYPES" || num(word()?)? != count {
        return Err(invalid("VTK connectivity counts disagree"));
    }
    let mut cells = Vec::new();
    for ids in nodes {
        let kind = match num(word()?)? {
            5 => 2,
            9 => 3,
            10 => 4,
            12 => 5,
            13 => 6,
            14 => 7,
            _ => return Err(invalid("unsupported VTK type")),
        };
        cells.push(element(kind, &ids)?);
    }
    HybridMesh::new(p, cells).map_err(invalid)
}
