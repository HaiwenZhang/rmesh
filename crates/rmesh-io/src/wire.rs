//! MSH 4.1. A text header does not imply that the next byte is whitespace:
//! a binary tag can start with LF, CR, TAB, or space.
use super::{
    invalid,
    model::{Element, Entity, Model, Node, shape},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::{Result, Write},
};

#[derive(Clone, Debug, PartialEq)]
pub struct Periodic {
    pub dim: usize,
    pub slave: usize,
    pub master: usize,
    pub affine: Vec<f64>,
    pub pairs: Vec<(usize, usize)>,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Association {
    Node,
    Element,
    ElementNode,
}
impl Association {
    fn section(self) -> &'static str {
        match self {
            Self::Node => "NodeData",
            Self::Element => "ElementData",
            Self::ElementNode => "ElementNodeData",
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct Field {
    pub association: Association,
    pub strings: Vec<String>,
    pub reals: Vec<f64>,
    /// Time step, component count, record count, optional partition and other tags.
    pub integers: Vec<i32>,
    pub values: BTreeMap<usize, Vec<f64>>,
}
impl Field {
    fn width(&self) -> Result<usize> {
        let n = *self
            .integers
            .get(1)
            .ok_or_else(|| invalid("missing field component count"))?;
        if n <= 0 {
            return Err(invalid("invalid component count"));
        }
        Ok(n as usize)
    }
    fn count(&self) -> Result<usize> {
        self.integers
            .get(2)
            .and_then(|&i| i.try_into().ok())
            .ok_or_else(|| invalid("bad field count"))
    }
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Extras {
    pub periodic: Vec<Periodic>,
    pub fields: Vec<Field>,
    pub interpolation_schemes: Vec<String>,
}
impl Model {
    /// Check that a geometry-only operation will not lose field or periodic data.
    pub fn editable(&self) -> Result<()> {
        self.validate()?;
        if !self.extras.fields.is_empty()
            || !self.extras.periodic.is_empty()
            || !self.extras.interpolation_schemes.is_empty()
        {
            return Err(invalid(
                "geometry edit requires field transfer or periodic remapping; refusing to discard data",
            ));
        }
        Ok(())
    }
    pub(crate) fn validate_extras(&self) -> Result<()> {
        for link in &self.extras.periodic {
            if link.dim > 2
                || !self.entities.contains_key(&(link.dim, link.slave))
                || !self.entities.contains_key(&(link.dim, link.master))
                || !matches!(link.affine.len(), 0 | 16)
                || link.affine.iter().any(|v| !v.is_finite())
            {
                return Err(invalid("bad periodic entities or affine transform"));
            }
            let mut a = BTreeSet::new();
            let mut b = BTreeSet::new();
            for &(u, v) in &link.pairs {
                if !self.nodes.contains_key(&u)
                    || !self.nodes.contains_key(&v)
                    || !a.insert(u)
                    || !b.insert(v)
                {
                    return Err(invalid("invalid periodic node pairing"));
                }
            }
        }
        for field in &self.extras.fields {
            if field.strings.is_empty()
                || field.strings.iter().any(|s| s.contains(['\r', '\n']))
                || field.count()? != field.values.len()
            {
                return Err(invalid("invalid field tags"));
            }
            let n = field.width()?;
            for (id, row) in &field.values {
                let scale = match field.association {
                    Association::Node if self.nodes.contains_key(id) => 1,
                    Association::Node => return Err(invalid("unknown field node")),
                    Association::Element | Association::ElementNode => {
                        let e = self
                            .elements
                            .get(id)
                            .ok_or_else(|| invalid("unknown field element"))?;
                        if field.association == Association::ElementNode {
                            e.nodes.len()
                        } else {
                            1
                        }
                    }
                };
                if n.checked_mul(scale) != Some(row.len()) {
                    return Err(invalid("field row width does not match element"));
                }
            }
        }
        Ok(())
    }
}
struct Input<'a> {
    buf: &'a [u8],
    binary: bool,
    big: bool,
}
impl<'a> Input<'a> {
    fn line(&mut self) -> Result<&'a str> {
        let (line, rest) = self.buf.split_at(
            self.buf
                .iter()
                .position(|x| *x == 10)
                .unwrap_or(self.buf.len()),
        );
        if line.is_empty() && rest.is_empty() {
            return Err(invalid("missing MSH line"));
        }
        self.buf = rest.get(1..).unwrap_or_default();
        std::str::from_utf8(line)
            .map(str::trim)
            .map_err(|_| invalid("bad MSH text"))
    }
    fn token(&mut self) -> Result<&'a str> {
        self.buf = self.buf.trim_ascii_start();
        let n = self
            .buf
            .iter()
            .position(u8::is_ascii_whitespace)
            .unwrap_or(self.buf.len());
        if n == 0 {
            return Err(invalid("unexpected end of MSH"));
        }
        let (token, rest) = self.buf.split_at(n);
        self.buf = rest;
        std::str::from_utf8(token).map_err(|_| invalid("bad MSH token"))
    }
    fn ascii<T: std::str::FromStr>(&mut self) -> Result<T> {
        self.token()?.parse().map_err(|_| invalid("bad MSH number"))
    }
    fn bytes<const N: usize>(&mut self) -> Result<[u8; N]> {
        let (b, rest) = self
            .buf
            .split_at_checked(N)
            .ok_or_else(|| invalid("truncated binary payload"))?;
        let mut a: [u8; N] = b.try_into().map_err(|_| invalid("bad word size"))?;
        if self.big {
            a.reverse()
        }
        self.buf = rest;
        Ok(a)
    }
    fn int(&mut self) -> Result<i32> {
        if self.binary {
            Ok(i32::from_le_bytes(self.bytes()?))
        } else {
            self.ascii()
        }
    }
    fn tag(&mut self) -> Result<usize> {
        self.int()?
            .try_into()
            .map_err(|_| invalid("negative MSH tag"))
    }
    fn size(&mut self) -> Result<usize> {
        if self.binary {
            usize::try_from(u64::from_le_bytes(self.bytes()?)).map_err(|_| invalid("size overflow"))
        } else {
            self.ascii()
        }
    }
    fn real(&mut self) -> Result<f64> {
        if self.binary {
            Ok(f64::from_le_bytes(self.bytes()?))
        } else {
            self.ascii()
        }
    }
    fn dims(&mut self) -> Result<usize> {
        let d = self.tag()?;
        if d > 3 {
            return Err(invalid("bad dimension"));
        }
        Ok(d)
    }
    fn field(&mut self, association: Association) -> Result<Field> {
        let mut strings = vec![];
        let mut reals = vec![];
        let mut integers = vec![];
        let n = self.ascii::<usize>()?;
        if !self.line()?.is_empty() {
            return Err(invalid("expected field string tags on separate lines"));
        }
        for _ in 0..n {
            let line = self.line()?;
            strings.push(
                line.strip_prefix('"')
                    .and_then(|s| s.strip_suffix('"'))
                    .ok_or_else(|| invalid("unquoted data label"))?
                    .into(),
            )
        }
        for _ in 0..self.ascii::<usize>()? {
            reals.push(self.ascii()?)
        }
        for _ in 0..self.ascii::<usize>()? {
            integers.push(self.ascii()?)
        }
        if self.binary && !self.line()?.is_empty() {
            return Err(invalid("unexpected text before binary field"));
        }
        let mut f = Field {
            association,
            strings,
            reals,
            integers,
            values: BTreeMap::new(),
        };
        let width = f.width()?;
        for _ in 0..f.count()? {
            let id = self.tag()?;
            let scale = if association == Association::ElementNode {
                self.tag()?
            } else {
                1
            };
            let n = width
                .checked_mul(scale)
                .ok_or_else(|| invalid("field width overflow"))?;
            let mut values = Vec::new();
            for _ in 0..n {
                values.push(self.real()?)
            }
            if f.values.insert(id, values).is_some() {
                return Err(invalid("duplicate field tag"));
            }
        }
        Ok(f)
    }
    fn entities(&mut self, m: &mut Model) -> Result<()> {
        let counts = [self.size()?, self.size()?, self.size()?, self.size()?];
        for (dim, n) in counts.into_iter().enumerate() {
            for _ in 0..n {
                let id = self.tag()?;
                let mut e = Entity::default();
                for _ in 0..if dim == 0 { 3 } else { 6 } {
                    e.bbox.push(self.real()?)
                }
                for _ in 0..self.size()? {
                    e.groups.push(self.tag()?)
                }
                if dim > 0 {
                    for _ in 0..self.size()? {
                        e.boundary.push(i64::from(self.int()?))
                    }
                }
                if m.entities.insert((dim, id), e).is_some() {
                    return Err(invalid("duplicate entity"));
                }
            }
        }
        Ok(())
    }
    fn blocks(&mut self, m: &mut Model, nodes: bool) -> Result<()> {
        let (blocks, total, lo, hi) = (self.size()?, self.size()?, self.size()?, self.size()?);
        for _ in 0..blocks {
            let entity = (self.dims()?, self.tag()?);
            let kind = self.tag()?;
            let count = self.size()?;
            if count > total {
                return Err(invalid("invalid MSH block size"));
            }
            if nodes {
                if kind > 1 {
                    return Err(invalid("bad parametric flag"));
                }
                let mut ids = vec![];
                for _ in 0..count {
                    ids.push(self.size()?)
                }
                for id in ids {
                    let xyz = [self.real()?, self.real()?, self.real()?];
                    let mut param = vec![];
                    for _ in 0..kind * entity.0 {
                        param.push(self.real()?)
                    }
                    if m.nodes.insert(id, Node { xyz, entity, param }).is_some() {
                        return Err(invalid("duplicate node"));
                    }
                }
            } else {
                let (dim, width) = shape(kind)?;
                if dim != entity.0 {
                    return Err(invalid("inconsistent element dimension"));
                }
                for _ in 0..count {
                    let id = self.size()?;
                    let mut v = Vec::new();
                    for _ in 0..width {
                        v.push(self.size()?)
                    }
                    if m.elements
                        .insert(
                            id,
                            Element {
                                kind,
                                entity,
                                nodes: v,
                            },
                        )
                        .is_some()
                    {
                        return Err(invalid("duplicate element"));
                    }
                }
            }
        }
        let matches = if nodes {
            tag_limits(&m.nodes)
        } else {
            tag_limits(&m.elements)
        };
        if matches != Some((total, lo, hi)) {
            return Err(invalid("inconsistent MSH tag bounds"));
        }
        Ok(())
    }
}
fn tag_limits<T>(m: &BTreeMap<usize, T>) -> Option<(usize, usize, usize)> {
    Some((m.len(), *m.keys().next()?, *m.keys().next_back()?))
}
impl Model {
    pub fn read41(text: &str) -> Result<Self> {
        Self::decode41(text.as_bytes())
    }
    pub fn decode41(data: &[u8]) -> Result<Self> {
        let mut r = Input {
            buf: data,
            binary: false,
            big: false,
        };
        let mut m = Self::default();
        let mut seen = BTreeSet::new();
        if r.line()? != "$MeshFormat" {
            return Err(invalid("missing MSH header"));
        }
        let header: Vec<_> = r.line()?.split_whitespace().collect();
        r.binary = match header.as_slice() {
            ["4.1", "0", "8"] => false,
            ["4.1", "1", "8"] => true,
            _ => return Err(invalid("expected MSH 4.1 with 8-byte sizes")),
        };
        if r.binary {
            r.big = match r.bytes::<4>()? {
                [1, 0, 0, 0] => false,
                [0, 0, 0, 1] => true,
                _ => return Err(invalid("bad MSH byte order")),
            }
        }
        if r.token()? != "$EndMeshFormat" || !r.line()?.is_empty() {
            return Err(invalid("bad MSH header end"));
        }
        while !r.buf.trim_ascii_start().is_empty() {
            let key = r
                .token()?
                .strip_prefix('$')
                .ok_or_else(|| invalid("expected MSH section"))?;
            if !r.line()?.is_empty() {
                return Err(invalid("invalid section header"));
            }
            if !matches!(
                key,
                "NodeData" | "ElementData" | "ElementNodeData" | "InterpolationScheme"
            ) && !seen.insert(key)
            {
                return Err(invalid("duplicate MSH section"));
            }
            match key {
                "PhysicalNames" => {
                    let n: usize = r.ascii()?;
                    for _ in 0..n {
                        let k = (r.ascii()?, r.ascii()?);
                        let name = r
                            .line()?
                            .strip_prefix('"')
                            .and_then(|s| s.strip_suffix('"'))
                            .ok_or_else(|| invalid("unquoted physical name"))?;
                        if m.names.insert(k, name.to_owned()).is_some() {
                            return Err(invalid("duplicate physical name"));
                        }
                    }
                }
                "Entities" => r.entities(&mut m)?,
                "Nodes" => r.blocks(&mut m, true)?,
                "Elements" => r.blocks(&mut m, false)?,
                "Periodic" => {
                    for _ in 0..r.size()? {
                        let mut link = Periodic {
                            dim: r.dims()?,
                            slave: r.tag()?,
                            master: r.tag()?,
                            affine: vec![],
                            pairs: vec![],
                        };
                        for _ in 0..r.size()? {
                            link.affine.push(r.real()?)
                        }
                        for _ in 0..r.size()? {
                            link.pairs.push((r.size()?, r.size()?))
                        }
                        m.extras.periodic.push(link);
                    }
                }
                "NodeData" => m.extras.fields.push(r.field(Association::Node)?),
                "ElementData" => m.extras.fields.push(r.field(Association::Element)?),
                "ElementNodeData" => m.extras.fields.push(r.field(Association::ElementNode)?),
                "InterpolationScheme" => {
                    let mut scheme = String::new();
                    loop {
                        let line = r.line()?;
                        if line == "$EndInterpolationScheme" {
                            break;
                        }
                        scheme.push_str(line);
                        scheme.push('\n')
                    }
                    m.extras.interpolation_schemes.push(scheme);
                    continue;
                }
                _ => return Err(invalid(&format!("unsupported MSH section: {key}"))),
            }
            if r.token()? != format!("$End{key}") {
                return Err(invalid("wrong MSH section footer"));
            }
        }
        m.validate()?;
        Ok(m)
    }
}

struct Output<W> {
    w: W,
    binary: bool,
    first: bool,
}
impl<W: Write> Output<W> {
    fn word<T: std::fmt::Display>(&mut self, x: T, b: &[u8]) -> Result<()> {
        if self.binary {
            return self.w.write_all(b);
        }
        if !self.first {
            write!(self.w, " ")?
        }
        self.first = false;
        write!(self.w, "{x}")
    }
    fn size(&mut self, x: usize) -> Result<()> {
        self.word(x, &(x as u64).to_le_bytes())
    }
    fn tag(&mut self, x: usize) -> Result<()> {
        self.int(x.try_into().map_err(|_| invalid("MSH int overflow"))?)
    }
    fn int(&mut self, x: i32) -> Result<()> {
        self.word(x, &x.to_le_bytes())
    }
    fn real(&mut self, x: f64) -> Result<()> {
        self.word(x, &x.to_le_bytes())
    }
    fn line(&mut self) -> Result<()> {
        if !self.binary {
            writeln!(self.w)?;
            self.first = true
        }
        Ok(())
    }
    fn end(&mut self, key: &str) -> Result<()> {
        if self.binary {
            writeln!(self.w)?
        }
        writeln!(self.w, "$End{key}")
    }
    fn head<T>(&mut self, key: &str, n: usize, m: &BTreeMap<usize, T>) -> Result<()> {
        let (count, lo, hi) = tag_limits(m).ok_or_else(|| invalid("empty section"))?;
        writeln!(self.w, "${key}")?;
        for x in [n, count, lo, hi] {
            self.size(x)?
        }
        self.line()
    }
    fn block(&mut self, (d, t): (usize, usize), flag: usize, count: usize) -> Result<()> {
        self.tag(d)?;
        self.tag(t)?;
        self.tag(flag)?;
        self.size(count)?;
        self.line()
    }
}
impl Model {
    pub fn write41(&self, w: impl Write) -> Result<()> {
        self.encode41(w, false)
    }
    pub fn write41_binary(&self, w: impl Write) -> Result<()> {
        self.encode41(w, true)
    }
    /// 64-bit size fields. Binary output is little endian.
    pub fn encode41(&self, w: impl Write, binary: bool) -> Result<()> {
        self.validate()?;
        let mut o = Output {
            w,
            binary,
            first: true,
        };
        writeln!(o.w, "$MeshFormat\n4.1 {} 8", usize::from(binary))?;
        if binary {
            o.int(1)?;
            writeln!(o.w)?
        }
        writeln!(o.w, "$EndMeshFormat\n$PhysicalNames\n{}", self.names.len())?;
        for ((d, id), name) in &self.names {
            writeln!(o.w, "{d} {id} \"{name}\"")?
        }
        writeln!(o.w, "$EndPhysicalNames\n$Entities")?;
        for d in 0..4 {
            o.size(self.entities.keys().filter(|k| k.0 == d).count())?
        }
        o.line()?;
        for (&(dim, id), e) in &self.entities {
            o.tag(id)?;
            for &x in &e.bbox {
                o.real(x)?
            }
            o.size(e.groups.len())?;
            for &i in &e.groups {
                o.tag(i)?
            }
            if dim > 0 {
                o.size(e.boundary.len())?;
                for &b in &e.boundary {
                    o.int(
                        b.try_into()
                            .map_err(|_| invalid("boundary ID out of range"))?,
                    )?
                }
            }
            o.line()?
        }
        o.end("Entities")?;
        let mut groups = BTreeMap::new();
        for (&id, n) in &self.nodes {
            groups
                .entry((n.entity, usize::from(!n.param.is_empty())))
                .or_insert_with(Vec::new)
                .push(id)
        }
        o.head("Nodes", groups.len(), &self.nodes)?;
        for ((entity, k), ids) in groups {
            o.block(entity, k, ids.len())?;
            for &i in &ids {
                o.size(i)?;
                o.line()?
            }
            for i in ids {
                let n = &self.nodes[&i];
                for &x in n.xyz.iter().chain(&n.param) {
                    o.real(x)?
                }
                o.line()?
            }
        }
        o.end("Nodes")?;
        let mut groups = BTreeMap::new();
        for (&id, e) in &self.elements {
            groups
                .entry((e.entity, e.kind))
                .or_insert_with(Vec::new)
                .push(id)
        }
        o.head("Elements", groups.len(), &self.elements)?;
        for ((entity, k), ids) in groups {
            o.block(entity, k, ids.len())?;
            for i in ids {
                o.size(i)?;
                for &j in &self.elements[&i].nodes {
                    o.size(j)?
                }
                o.line()?
            }
        }
        o.end("Elements")?;
        if !self.extras.periodic.is_empty() {
            writeln!(o.w, "$Periodic")?;
            o.size(self.extras.periodic.len())?;
            o.line()?;
            for p in &self.extras.periodic {
                o.tag(p.dim)?;
                o.tag(p.slave)?;
                o.tag(p.master)?;
                o.line()?;
                o.size(p.affine.len())?;
                for &x in &p.affine {
                    o.real(x)?
                }
                o.line()?;
                o.size(p.pairs.len())?;
                o.line()?;
                for &(a, b) in &p.pairs {
                    o.size(a)?;
                    o.size(b)?;
                    o.line()?
                }
            }
            o.end("Periodic")?
        }
        for scheme in &self.extras.interpolation_schemes {
            writeln!(
                o.w,
                "$InterpolationScheme\n{}\n$EndInterpolationScheme",
                scheme.trim_end()
            )?
        }
        for field in &self.extras.fields {
            let key = field.association.section();
            writeln!(o.w, "${key}\n{}", field.strings.len())?;
            for s in &field.strings {
                writeln!(o.w, "\"{s}\"")?
            }
            writeln!(o.w, "{}", field.reals.len())?;
            for v in &field.reals {
                writeln!(o.w, "{v}")?
            }
            writeln!(o.w, "{}", field.integers.len())?;
            for v in &field.integers {
                writeln!(o.w, "{v}")?
            }
            for (&id, row) in &field.values {
                o.tag(id)?;
                if field.association == Association::ElementNode {
                    o.tag(row.len() / field.width()?)?
                }
                for &x in row {
                    o.real(x)?
                }
                o.line()?
            }
            o.end(key)?
        }
        Ok(())
    }
}
