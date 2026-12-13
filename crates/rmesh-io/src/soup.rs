//! Closed triangular STL and PLY inputs. Exact STL vertex welding only.
use super::invalid;
use rmesh_cdt::volume::Surface;
use rmesh_core::Point;
use std::{
    collections::BTreeMap,
    io::{Read, Result},
    path::Path,
};
pub struct Sheet {
    pub points: Vec<Point>,
    pub faces: Vec<([usize; 3], u32)>,
}
impl Sheet {
    pub fn closed(self) -> Result<Surface> {
        Surface::new(self.points, self.faces).map_err(invalid)
    }
    pub fn selected(&self, tag: Option<u32>) -> Result<(Vec<Point>, Vec<[usize; 3]>)> {
        let mut p = Vec::new();
        let mut ids = BTreeMap::new();
        let mut tris = Vec::new();
        for &(tri, t) in &self.faces {
            if tag.is_some_and(|wanted| wanted != t) {
                continue;
            }
            if tri.iter().any(|&j| j >= self.points.len()) {
                return Err(invalid("invalid sheet index"));
            }
            tris.push(tri.map(|j| {
                *ids.entry(j).or_insert_with(|| {
                    p.push(self.points[j]);
                    p.len() - 1
                })
            }));
        }
        if tris.is_empty() {
            return Err(invalid("empty wall patch"));
        }
        Ok((p, tris))
    }
}
pub fn load_surface(path: &str) -> Result<Surface> {
    load_sheet(path)?.closed()
}
pub fn load_sheet(path: &str) -> Result<Sheet> {
    let data = std::fs::read(path)?;
    match Path::new(path)
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase()
        .as_str()
    {
        "stl" => parse_stl(&data),
        "ply" => parse_ply(&data),
        _ => super::plc::obj(std::str::from_utf8(&data).map_err(|_| invalid("expected text OBJ"))?),
    }
}
fn stl_points(points: Vec<Point>) -> Result<Sheet> {
    let mut ids = BTreeMap::new();
    let mut p = Vec::new();
    let mut faces = Vec::new();
    for t in points.as_chunks::<3>().0 {
        let tri = std::array::from_fn(|i| {
            let v = t[i];
            *ids.entry(v.map(|x| if x == 0. { 0 } else { x.to_bits() }))
                .or_insert_with(|| {
                    p.push(v);
                    p.len() - 1
                })
        });
        faces.push((tri, 1));
    }
    Ok(Sheet { points: p, faces })
}
pub fn stl(data: &[u8]) -> Result<Surface> {
    parse_stl(data)?.closed()
}
fn parse_stl(data: &[u8]) -> Result<Sheet> {
    let mut p = Vec::new();
    if data.len() >= 84 {
        let count = u32::from_le_bytes(data[80..84].try_into().map_err(|_| invalid("STL header"))?);
        if data.len() as u64 == 84 + 50 * u64::from(count) {
            for record in data[84..].as_chunks::<50>().0 {
                for v in record[12..48].as_chunks::<12>().0 {
                    let mut q = [0.; 3];
                    for (x, b) in q.iter_mut().zip(v.as_chunks::<4>().0) {
                        *x = f32::from_le_bytes(*b) as f64;
                    }
                    p.push(q);
                }
            }
            return stl_points(p);
        }
    }
    let mut state = 0;
    for line in std::str::from_utf8(data)
        .map_err(|_| invalid("bad binary STL length"))?
        .lines()
    {
        let words: Vec<_> = line.split_whitespace().collect();
        match (state, words.as_slice()) {
            (_, []) => {}
            (0, ["solid", ..]) => state = 1,
            (1, ["facet", "normal", _, _, _]) => state = 2,
            (2, ["outer", "loop"]) => state = 3,
            (3..=5, ["vertex", x, y, z]) => {
                let val = |s: &str| s.parse().map_err(|_| invalid("bad STL coordinate"));
                p.push([val(x)?, val(y)?, val(z)?]);
                state += 1
            }
            (6, ["endloop"]) => state = 7,
            (7, ["endfacet"]) => state = 1,
            (1, ["endsolid", ..]) => state = 0,
            _ => return Err(invalid("invalid ASCII STL facet or binary length")),
        }
    }
    if state != 0 {
        return Err(invalid("truncated STL"));
    }
    stl_points(p)
}
enum Values<'a> {
    Ascii(std::str::SplitWhitespace<'a>),
    Binary(&'a [u8], bool),
}
impl Values<'_> {
    fn value(&mut self, t: &str) -> Result<f64> {
        let Self::Binary(bytes, le) = self else {
            if let Self::Ascii(it) = self {
                return it
                    .next()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| invalid("bad PLY scalar"));
            }
            return Err(invalid("invalid PLY format"));
        };
        macro_rules! get {
            ($ty:ty) => {{
                let mut b = [0; std::mem::size_of::<$ty>()];
                bytes.read_exact(&mut b)?;
                if *le {
                    <$ty>::from_le_bytes(b) as f64
                } else {
                    <$ty>::from_be_bytes(b) as f64
                }
            }};
        }
        Ok(match t {
            "float" | "float32" => get!(f32),
            "double" | "float64" => get!(f64),
            "char" | "int8" => get!(i8),
            "uchar" | "uint8" => get!(u8),
            "short" | "int16" => get!(i16),
            "ushort" | "uint16" => get!(u16),
            "int" | "int32" => get!(i32),
            "uint" | "uint32" => get!(u32),
            _ => return Err(invalid("unsupported PLY numeric type")),
        })
    }
    fn index(&mut self, t: &str) -> Result<usize> {
        let n = self.value(t)?;
        if !(0.0..=u32::MAX as f64).contains(&n) || n.fract() != 0. {
            return Err(invalid("bad PLY index"));
        }
        Ok(n as usize)
    }
}
pub fn ply(data: &[u8]) -> Result<Surface> {
    parse_ply(data)?.closed()
}
fn parse_ply(data: &[u8]) -> Result<Sheet> {
    let mut rest = data;
    let mut fields = Vec::new();
    let mut props = Vec::new();
    let (mut nv, mut nf, mut fmt) = (None, None, None);
    let mut first = true;
    loop {
        let e = rest
            .iter()
            .position(|&b| b == 10)
            .ok_or_else(|| invalid("missing end_header"))?;
        let line = std::str::from_utf8(&rest[..e]).map_err(|_| invalid("PLY header"))?;
        rest = &rest[e + 1..];
        let words: Vec<_> = line.split_whitespace().collect();
        if first {
            if words != ["ply"] {
                return Err(invalid("bad PLY signature"));
            }
            first = false;
            continue;
        }
        match words.as_slice() {
            ["format", kind, "1.0"] if fmt.is_none() => fmt = Some(*kind),
            ["comment" | "obj_info", ..] | [] => {}
            ["element", "vertex", n] if nv.is_none() => {
                nv = Some(n.parse::<usize>().map_err(|_| invalid("vertex count"))?)
            }
            ["property", t, name] if nv.is_some() && nf.is_none() => fields.push((*t, *name)),
            ["element", "face", n] if nv.is_some() && nf.is_none() => {
                nf = Some(n.parse::<usize>().map_err(|_| invalid("face count"))?)
            }
            ["property", "list", a, b, "vertex_indices" | "vertex_index"] if nf.is_some() => {
                props.push((*a, *b, "indices"))
            }
            ["property", t, name] if nf.is_some() => props.push(("", *t, *name)),
            ["end_header"] => break,
            _ => return Err(invalid("expected vertex then triangle face elements")),
        }
    }
    if ["x", "y", "z"]
        .iter()
        .any(|v| fields.iter().filter(|(_, s)| s == v).count() != 1)
        || props.iter().filter(|(t, _, _)| !t.is_empty()).count() != 1
    {
        return Err(invalid("missing PLY coordinates or index list"));
    }
    let mut src = match fmt {
        Some("ascii") => Values::Ascii(
            std::str::from_utf8(rest)
                .map_err(|_| invalid("non-ASCII PLY"))?
                .split_whitespace(),
        ),
        Some("binary_little_endian") => Values::Binary(rest, true),
        Some("binary_big_endian") => Values::Binary(rest, false),
        _ => return Err(invalid("unsupported PLY format")),
    };
    let mut p = Vec::new();
    let mut faces = Vec::new();
    for _ in 0..nv.ok_or_else(|| invalid("missing vertices"))? {
        let mut v = [0.; 3];
        for &(t, name) in &fields {
            let x = src.value(t)?;
            if let Some(i) = ["x", "y", "z"].iter().position(|s| *s == name) {
                v[i] = x
            }
        }
        p.push(v)
    }
    for _ in 0..nf.ok_or_else(|| invalid("missing faces"))? {
        let mut tri = [0; 3];
        let mut tag = 1;
        for &(count, t, name) in &props {
            if !count.is_empty() {
                if src.index(count)? != 3 {
                    return Err(invalid("only PLY triangles supported"));
                }
                for i in &mut tri {
                    *i = src.index(t)?
                }
            } else if name == "patch" {
                tag = src.index(t)? as u32
            } else {
                src.value(t)?;
            }
        }
        faces.push((tri, tag));
    }
    if match src {
        Values::Ascii(mut it) => it.next().is_some(),
        Values::Binary(b, _) => !b.is_empty(),
    } {
        return Err(invalid("extra PLY payload"));
    }
    Ok(Sheet { points: p, faces })
}
