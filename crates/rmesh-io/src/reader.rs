use super::{invalid, mixed::element};
use rmesh_core::Mesh;
use rmesh_core::Point;
use rmesh_hybrid::{Cell, HybridMesh};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::{Read, Result, Write},
};

struct Input<'a>(&'a [u8]);
impl<'a> Input<'a> {
    fn word(&mut self) -> Result<&'a str> {
        self.0 = self.0.trim_ascii_start();
        let n = self
            .0
            .iter()
            .position(u8::is_ascii_whitespace)
            .unwrap_or(self.0.len());
        if n == 0 {
            return Err(invalid("unexpected end of MSH"));
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        std::str::from_utf8(a).map_err(|_| invalid("invalid MSH text"))
    }
    fn expect(&mut self, expected: &str) -> Result<()> {
        if self.word()? != expected {
            return Err(invalid(&format!("expected {expected}")));
        }
        Ok(())
    }
    // Consume just the header line. Binary IDs may start with a whitespace byte.
    fn newline(&mut self) -> Result<()> {
        self.0 = self
            .0
            .strip_prefix(b"\r\n")
            .or_else(|| self.0.strip_prefix(b"\n"))
            .ok_or_else(|| invalid("missing binary separator"))?;
        Ok(())
    }
    fn integer(&mut self, binary: bool) -> Result<usize> {
        if !binary {
            return self
                .word()?
                .parse()
                .map_err(|_| invalid("invalid MSH integer"));
        }
        let mut b = [0; 4];
        self.0.read_exact(&mut b)?;
        i32::from_le_bytes(b)
            .try_into()
            .map_err(|_| invalid("negative MSH integer"))
    }
    fn real(&mut self, binary: bool) -> Result<f64> {
        if !binary {
            return self
                .word()?
                .parse()
                .map_err(|_| invalid("invalid MSH coordinate"));
        }
        let mut b = [0; 8];
        self.0.read_exact(&mut b)?;
        Ok(f64::from_le_bytes(b))
    }
}
/// Reads linear XY triangles or XYZ tetrahedra from MSH 2.2 (ASCII or little endian).
/// Only geometry and connectivity are retained. Physical groups and fields are discarded.
pub fn read_msh<const N: usize>(data: &[u8]) -> Result<Mesh<N>> {
    let (points, cells) = parse(
        data,
        N.checked_sub(1).ok_or_else(|| invalid("bad dimension"))?,
        None,
    )?;
    let cells = cells
        .iter()
        .map(|c| {
            c.nodes()
                .try_into()
                .map_err(|_| invalid("expected simplex"))
        })
        .collect::<Result<Vec<[usize; N]>>>()?;
    Mesh::new(points, cells).map_err(invalid)
}
pub fn read_hybrid_msh(data: &[u8], dim: usize) -> Result<HybridMesh> {
    let (p, c) = parse(data, dim, None)?;
    HybridMesh::new(p, c).map_err(invalid)
}
fn parse(
    data: &[u8],
    dim: usize,
    mut doc: Option<&mut MshTags>,
) -> Result<(Vec<Point>, Vec<Cell>)> {
    if !matches!(dim, 2 | 3) {
        return Err(invalid("expected Tri3 or Tet4"));
    }
    let mut r = Input(data);
    r.expect("$MeshFormat")?;
    r.expect("2.2")?;
    let binary = match r.word()? {
        "0" => false,
        "1" => true,
        _ => return Err(invalid("invalid encoding")),
    };
    r.expect("8")?;
    if binary {
        r.newline()?;
        if r.integer(true)? != 1 {
            return Err(invalid("expected little endian"));
        }
    }
    r.expect("$EndMeshFormat")?;
    let mut section = r.word()?;
    if section == "$PhysicalNames" {
        let count = r.integer(false)?;
        for _ in 0..count {
            let d = r.integer(false)?;
            let id = r.integer(false)?;
            let rest = r.0.trim_ascii_start();
            let end = rest
                .iter()
                .position(|&b| b == b'\n')
                .ok_or_else(|| invalid("missing physical name"))?;
            let name = std::str::from_utf8(&rest[..end])
                .map_err(|_| invalid("physical name is not UTF-8"))?
                .trim();
            if name.len() < 2 || !name.starts_with('"') || !name.ends_with('"') {
                return Err(invalid("expected quoted physical name"));
            }
            if let Some(meta) = doc.as_deref_mut()
                && meta
                    .names
                    .insert((d, id), name[1..name.len() - 1].to_string())
                    .is_some()
            {
                return Err(invalid("duplicate physical name"));
            }
            r.0 = &rest[end..];
        }
        r.expect("$EndPhysicalNames")?;
        section = r.word()?;
    }
    if section != "$Nodes" {
        return Err(invalid("missing nodes"));
    }
    let n = r.integer(false)?;
    if binary {
        r.newline()?
    }
    let mut ids = BTreeMap::new();
    let mut points = Vec::new();
    for i in 0..n {
        let id = r.integer(binary)?;
        if id == 0 || ids.insert(id, i).is_some() {
            return Err(invalid("invalid node id"));
        }
        if let Some(meta) = doc.as_deref_mut() {
            meta.node_ids.push(id)
        }
        points.push([r.real(binary)?, r.real(binary)?, r.real(binary)?]);
    }
    r.expect("$EndNodes")?;
    r.expect("$Elements")?;
    let mut left = r.integer(false)?;
    if binary {
        r.newline()?
    }
    let mut cells = Vec::new();
    let mut seen = BTreeSet::new();
    while left > 0 {
        let mut id = 0;
        let (kind, count, tags) = if binary {
            (r.integer(true)?, r.integer(true)?, r.integer(true)?)
        } else {
            id = r.integer(false)?;
            if id == 0 || !seen.insert(id) {
                return Err(invalid("invalid element id"));
            }
            (r.integer(false)?, 1, r.integer(false)?)
        };
        if count == 0 || count > left {
            return Err(invalid("invalid element block"));
        }
        let size = match kind {
            15 => 1,
            1 => 2,
            2 => 3,
            3 => 4,
            4 if dim == 3 => 4,
            5 if dim == 3 => 8,
            6 if dim == 3 => 6,
            7 if dim == 3 => 5,
            _ => return Err(invalid("unsupported MSH cell type")),
        };
        for _ in 0..count {
            if binary {
                id = r.integer(true)?;
                if id == 0 || !seen.insert(id) {
                    return Err(invalid("invalid element id"));
                }
            }
            let mut values = Vec::new();
            for _ in 0..tags {
                let tag = if binary {
                    let mut bytes = [0; 4];
                    r.0.read_exact(&mut bytes)?;
                    i32::from_le_bytes(bytes)
                } else {
                    r.word()?
                        .parse::<i32>()
                        .map_err(|_| invalid("invalid tag"))?
                };
                if doc.is_some() {
                    values.push(tag)
                }
            }
            let mut c = [0; 8];
            for v in c.iter_mut().take(size) {
                *v = *ids
                    .get(&r.integer(binary)?)
                    .ok_or_else(|| invalid("unknown node id"))?
            }
            if let Some(meta) = doc.as_deref_mut() {
                meta.elements.push(MshElement {
                    id,
                    kind,
                    tags: values,
                    nodes: c[..size].to_vec(),
                });
            }
            if (dim == 2 && matches!(kind, 2 | 3)) || (dim == 3 && matches!(kind, 4..=7)) {
                cells.push(element(kind, &c[..size])?)
            }
        }
        left -= count;
    }
    r.expect("$EndElements")?;
    if let Some(meta) = doc {
        meta.has_extra_sections = !r.0.trim_ascii().is_empty()
    }
    Ok((points, cells))
}

/// Linear MSH 2.2 element, including lower-dimensional boundary entities.
#[derive(Debug, PartialEq)]
pub struct MshElement {
    pub id: usize,
    pub kind: usize,
    pub tags: Vec<i32>,
    /// Local zero-based node indices in this document.
    pub nodes: Vec<usize>,
}
#[derive(Debug, Default, PartialEq)]
pub struct MshTags {
    pub names: BTreeMap<(usize, usize), String>,
    pub node_ids: Vec<usize>,
    pub elements: Vec<MshElement>,
    pub has_extra_sections: bool,
}
/// Geometry and original labels stay together. Rebuilding the mesh invalidates this mapping.
pub struct MshDocument {
    mesh: HybridMesh,
    tags: MshTags,
}
impl MshDocument {
    pub fn read(data: &[u8], dim: usize) -> Result<Self> {
        let mut tags = MshTags::default();
        let (p, c) = parse(data, dim, Some(&mut tags))?;
        Ok(Self {
            mesh: HybridMesh::new(p, c).map_err(invalid)?,
            tags,
        })
    }
    pub fn mesh(&self) -> &HybridMesh {
        &self.mesh
    }
    pub fn tags(&self) -> &MshTags {
        &self.tags
    }
    pub fn write(&self, mut w: impl Write) -> Result<()> {
        let t = &self.tags;
        if t.has_extra_sections {
            return Err(invalid(
                "cannot round-trip extra MSH sections, e.g. field data",
            ));
        }
        writeln!(w, "$MeshFormat\n2.2 0 8\n$EndMeshFormat")?;
        if !t.names.is_empty() {
            writeln!(w, "$PhysicalNames\n{}", t.names.len())?;
            for ((d, id), name) in &t.names {
                writeln!(w, "{d} {id} \"{name}\"")?
            }
            writeln!(w, "$EndPhysicalNames")?;
        }
        writeln!(w, "$Nodes\n{}", t.node_ids.len())?;
        for (id, [x, y, z]) in t.node_ids.iter().zip(self.mesh.points()) {
            writeln!(w, "{id} {x} {y} {z}")?
        }
        writeln!(w, "$EndNodes\n$Elements\n{}", t.elements.len())?;
        for e in &t.elements {
            write!(w, "{} {} {}", e.id, e.kind, e.tags.len())?;
            for tag in &e.tags {
                write!(w, " {tag}")?
            }
            for &i in &e.nodes {
                write!(w, " {}", t.node_ids[i])?
            }
            writeln!(w)?;
        }
        writeln!(w, "$EndElements")
    }
}
