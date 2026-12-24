// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Files of a checkpoint: named arrays with a checksum, and a mesh in that form.
//!
//! The files have the names that MOOSE gives them. Their content is our own: MOOSE writes the
//! memory layout of its C++ classes, which no other program can read.

use mrs_core::{Error, Result};
use mrs_mesh::{ElemType, Mesh};
use std::collections::BTreeMap;
use std::path::Path;

const MAGIC: &[u8] = b"moose-rs store 1\n";

#[derive(Clone, Debug, PartialEq)]
enum Item {
    Reals(Vec<f64>),
    Ints(Vec<i64>),
    Text(String),
}

/// Arrays and texts by name.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Store(BTreeMap<String, Item>);

/// Checksum of gzip (CRC-32).
fn checksum(bytes: &[u8]) -> u32 {
    const TABLE: [u32; 256] = {
        let mut t = [0; 256];
        let mut i = 0;
        while i < 256 {
            let mut c = i as u32;
            let mut k = 0;
            while k < 8 {
                c = if c & 1 == 1 {
                    0xEDB8_8320 ^ (c >> 1)
                } else {
                    c >> 1
                };
                k += 1;
            }
            t[i] = c;
            i += 1;
        }
        t
    };
    let next = |c: u32, b: &u8| TABLE[((c ^ u32::from(*b)) & 255) as usize] ^ (c >> 8);
    !bytes.iter().fold(!0, next)
}

/// Splits off the first `n` bytes.
fn take<'a>(b: &mut &'a [u8], n: usize) -> Result<&'a [u8]> {
    let (a, rest) = b
        .split_at_checked(n)
        .ok_or_else(|| Error::io("the checkpoint file is cut short"))?;
    *b = rest;
    Ok(a)
}
fn length(b: &mut &[u8]) -> Result<usize> {
    let n = u64::from_le_bytes(take(b, 8)?.try_into().unwrap_or_default());
    usize::try_from(n).map_err(|_| Error::io("the checkpoint file has an impossible length"))
}
fn words<const N: usize>(b: &mut &[u8], n: usize) -> Result<Vec<[u8; N]>> {
    let size = (n.checked_mul(N)).ok_or_else(|| Error::io("an array is too long"))?;
    let whole = take(b, size)?.chunks_exact(N);
    Ok(whole.map(|c| c.try_into().unwrap_or([0; N])).collect())
}
fn text(b: &mut &[u8]) -> Result<String> {
    let n = length(b)?;
    let s = std::str::from_utf8(take(b, n)?);
    s.map(String::from)
        .map_err(|_| Error::io("the checkpoint file has an invalid text"))
}

impl Store {
    pub fn put_reals(&mut self, name: impl Into<String>, v: impl Into<Vec<f64>>) {
        self.0.insert(name.into(), Item::Reals(v.into()));
    }
    pub fn put_ints(&mut self, name: impl Into<String>, v: impl IntoIterator<Item = i64>) {
        self.0
            .insert(name.into(), Item::Ints(v.into_iter().collect()));
    }
    pub fn put_text(&mut self, name: impl Into<String>, v: impl Into<String>) {
        self.0.insert(name.into(), Item::Text(v.into()));
    }
    pub fn has(&self, name: &str) -> bool {
        self.0.contains_key(name)
    }
    /// Puts everything of another store under names that begin with `prefix`.
    pub fn nest(&mut self, prefix: &str, inner: Store) {
        let named = inner
            .0
            .into_iter()
            .map(|(k, v)| (format!("{prefix}{k}"), v));
        self.0.extend(named);
    }
    /// What [`Self::nest`] put under `prefix`.
    pub fn nested(&self, prefix: &str) -> Store {
        let from = self.0.range(prefix.to_string()..);
        let own = from.map_while(|(k, v)| Some((k.strip_prefix(prefix)?.to_string(), v.clone())));
        Store(own.collect())
    }
    pub fn names(&self) -> impl Iterator<Item = &str> {
        self.0.keys().map(|k| &**k)
    }
    pub fn reals(&self, name: &str) -> Result<&[f64]> {
        match self.0.get(name) {
            Some(Item::Reals(v)) => Ok(v),
            _ => Err(missing(name)),
        }
    }
    pub fn ints(&self, name: &str) -> Result<&[i64]> {
        match self.0.get(name) {
            Some(Item::Ints(v)) => Ok(v),
            _ => Err(missing(name)),
        }
    }
    pub fn text(&self, name: &str) -> Result<&str> {
        match self.0.get(name) {
            Some(Item::Text(v)) => Ok(v),
            _ => Err(missing(name)),
        }
    }

    pub fn to_bytes(&self) -> Vec<u8> {
        let mut b = Vec::new();
        let len = |b: &mut Vec<u8>, n: usize| b.extend((n as u64).to_le_bytes());
        len(&mut b, self.0.len());
        for (name, item) in &self.0 {
            len(&mut b, name.len());
            b.extend(name.as_bytes());
            match item {
                Item::Reals(v) => {
                    b.push(0);
                    len(&mut b, v.len());
                    v.iter().for_each(|x| b.extend(x.to_le_bytes()));
                }
                Item::Ints(v) => {
                    b.push(1);
                    len(&mut b, v.len());
                    v.iter().for_each(|x| b.extend(x.to_le_bytes()));
                }
                Item::Text(v) => {
                    b.push(2);
                    len(&mut b, v.len());
                    b.extend(v.as_bytes());
                }
            }
        }
        sealed(&b)
    }

    /// The store in a gzip archive written by [`Self::write`].
    pub fn from_archive(bytes: &[u8]) -> Result<Self> {
        Self::from_bytes(&unpack(bytes)?)
    }

    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let mut b = bytes
            .strip_prefix(MAGIC)
            .ok_or_else(|| Error::io("not a checkpoint written by moose-rs"))?;
        let sum = take(&mut b, 4)?;
        if checksum(b).to_le_bytes() != sum {
            return Err(Error::io("the checkpoint file is damaged"));
        }
        let mut all = BTreeMap::new();
        for _ in 0..length(&mut b)? {
            let name = text(&mut b)?;
            let item = match take(&mut b, 1)? {
                [0] => {
                    let n = length(&mut b)?;
                    let v = words(&mut b, n)?;
                    Item::Reals(v.into_iter().map(f64::from_le_bytes).collect())
                }
                [1] => {
                    let n = length(&mut b)?;
                    let v = words(&mut b, n)?;
                    Item::Ints(v.into_iter().map(i64::from_le_bytes).collect())
                }
                [2] => Item::Text(text(&mut b)?),
                _ => return Err(Error::io("the checkpoint file has an unknown entry")),
            };
            all.insert(name, item);
        }
        Ok(Self(all))
    }

    /// Writes to a file, as a gzip archive if its name ends with `.gz`.
    pub fn write(&self, file: &Path) -> Result<()> {
        let mut b = self.to_bytes();
        if file.extension().is_some_and(|e| e == "gz") {
            b = pack(&b);
        }
        std::fs::write(file, b)
            .map_err(|e| Error::io(format!("cannot write '{}': {e}", file.display())))
    }

    pub fn read(file: &Path) -> Result<Self> {
        let fail = |e: &dyn std::fmt::Display| {
            Error::io(format!("cannot read checkpoint '{}': {e}", file.display()))
        };
        let b = std::fs::read(file).map_err(|e| fail(&e))?;
        if file.extension().is_some_and(|e| e == "gz") {
            return Self::from_archive(&b).map_err(|e| fail(&e.message));
        }
        Self::from_bytes(&b).map_err(|e| fail(&e.message))
    }
}

/// Puts the head and the checksum of a store before its content.
pub fn sealed(content: &[u8]) -> Vec<u8> {
    let sum = checksum(content).to_le_bytes();
    [MAGIC, &sum, content].concat()
}

fn missing(name: &str) -> Error {
    Error::io(format!("the checkpoint has no '{name}'"))
}

/// A gzip archive (RFC 1952) that stores its content without compression.
fn pack(b: &[u8]) -> Vec<u8> {
    let mut out = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255];
    let n = b.len().div_ceil(0xffff).max(1);
    for i in 0..n {
        let part = &b[i * 0xffff..b.len().min((i + 1) * 0xffff)];
        let len = part.len() as u16;
        out.push(u8::from(i + 1 == n));
        out.extend(len.to_le_bytes());
        out.extend((!len).to_le_bytes());
        out.extend(part);
    }
    out.extend(checksum(b).to_le_bytes());
    out.extend((b.len() as u32).to_le_bytes());
    out
}

/// Content of an archive made by [`pack`].
fn unpack(b: &[u8]) -> Result<Vec<u8>> {
    let foreign = || Error::io("not a checkpoint written by moose-rs");
    let mut b = b
        .strip_prefix(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255])
        .ok_or_else(foreign)?;
    let mut out = Vec::new();
    loop {
        let [last @ (0 | 1), a, b0, c, d] = *take(&mut b, 5)? else {
            return Err(foreign());
        };
        let n = u16::from_le_bytes([a, b0]);
        if n != !u16::from_le_bytes([c, d]) {
            return Err(foreign());
        }
        out.extend(take(&mut b, usize::from(n))?);
        if last == 1 {
            break;
        }
    }
    // the content has its own checksum
    Ok(out)
}

const TYPES: [ElemType; 19] = [
    ElemType::Point,
    ElemType::Edge2,
    ElemType::Edge3,
    ElemType::Tri3,
    ElemType::Tri6,
    ElemType::Quad4,
    ElemType::Quad8,
    ElemType::Quad9,
    ElemType::Tet4,
    ElemType::Tet10,
    ElemType::Hex8,
    ElemType::Hex20,
    ElemType::Hex27,
    ElemType::Prism6,
    ElemType::Prism15,
    ElemType::Prism18,
    ElemType::Pyramid5,
    ElemType::Pyramid13,
    ElemType::Pyramid14,
];

/// A mesh as arrays.
pub fn store_mesh(m: &Mesh) -> Store {
    let mut s = Store::default();
    let ints = |v: &[u32]| v.iter().map(|&i| i64::from(i)).collect::<Vec<_>>();
    s.put_ints("dim", [m.dim as i64]);
    s.put_reals("nodes", m.nodes.concat());
    let place = |t: &ElemType| TYPES.iter().position(|u| u == t).unwrap_or(0) as i64;
    s.put_ints("types", m.types.iter().map(place));
    s.put_ints("conn", ints(&m.conn));
    s.put_ints("subdomain", m.subdomain.iter().map(|&i| i.into()));
    for (name, ids) in &m.integers {
        s.put_ints(format!("integers/{name}"), ids.iter().map(|&i| i as i64));
    }
    let names: Vec<&str> = m.integers.iter().map(|c| &*c.0).collect();
    s.put_text("integers", names.join("\n"));
    s.put_ints("file_numbers", ints(&m.file_numbers));
    s.put_ints("keeps_numbers", [m.keeps_numbers.into()]);
    let joined = m.joined.iter().flat_map(|&(a, b)| [a.into(), b.into()]);
    s.put_ints("joined", joined);
    let parents = m.parents.iter().flat_map(|(&a, &b)| [a.into(), b.into()]);
    s.put_ints("parents", parents);
    for (id, set) in &m.side_sets {
        let all = set.iter().flat_map(|&(e, k)| [e.into(), k.into()]);
        s.put_ints(format!("sides/{id}"), all);
    }
    for (id, set) in &m.node_sets {
        s.put_ints(format!("nodes/{id}"), ints(set));
    }
    for (id, name) in &m.block_names {
        s.put_text(format!("block/{id}"), name);
    }
    for (id, name) in &m.boundary_names {
        s.put_text(format!("boundary/{id}"), name);
    }
    s
}

/// The mesh of [`store_mesh`]; every number is checked.
pub fn mesh_of(s: &Store) -> Result<Mesh> {
    let wrong = |what: &str| Error::io(format!("the mesh of the checkpoint has invalid {what}"));
    let below = |v: &[i64], n: usize, what: &str| -> Result<Vec<u32>> {
        let one = |&i: &i64| u32::try_from(i).ok().filter(|&i| (i as usize) < n);
        (v.iter().map(one).collect::<Option<_>>()).ok_or_else(|| wrong(what))
    };
    let small = |v: i64, what: &str| i32::try_from(v).map_err(|_| wrong(what));
    let pairs = |name: &str| -> Result<Vec<[i64; 2]>> {
        let v = s.ints(name)?;
        if v.len() % 2 == 1 {
            return Err(wrong(name));
        }
        Ok(v.chunks_exact(2).map(|c| [c[0], c[1]]).collect())
    };
    let dim = match s.ints("dim")? {
        &[d @ 0..=3] => d as usize,
        _ => return Err(wrong("dimension")),
    };
    let mut m = Mesh::new(dim);
    let x = s.reals("nodes")?;
    if x.len() % 3 != 0 {
        return Err(wrong("nodes"));
    }
    m.nodes = x.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
    let (types, blocks) = (s.ints("types")?, s.ints("subdomain")?);
    let conn = below(s.ints("conn")?, m.nodes.len(), "elements")?;
    if types.len() != blocks.len() {
        return Err(wrong("blocks"));
    }
    let mut rest = &conn[..];
    for (&t, &b) in types.iter().zip(blocks) {
        let t = usize::try_from(t).ok().and_then(|t| TYPES.get(t));
        let t = *t.ok_or_else(|| wrong("element types"))?;
        let (nodes, after) = rest
            .split_at_checked(t.n_nodes())
            .ok_or_else(|| wrong("elements"))?;
        rest = after;
        m.add_elem(t, nodes, small(b, "blocks")?);
    }
    if !rest.is_empty() {
        return Err(wrong("elements"));
    }
    let n = m.n_elems();
    m.file_numbers = below(s.ints("file_numbers")?, usize::MAX, "node numbers")?;
    if ![0, m.nodes.len()].contains(&m.file_numbers.len()) {
        return Err(wrong("node numbers"));
    }
    for name in s.text("integers")?.lines() {
        let ids = s.ints(&format!("integers/{name}"))?;
        if ids.len() != n {
            return Err(wrong("numbers of elements"));
        }
        let ids = ids.iter().map(|&i| i as u64).collect();
        m.integers.push((name.to_string(), ids));
    }
    m.keeps_numbers = s.ints("keeps_numbers")? == [1];
    for [a, b] in pairs("joined")? {
        m.joined
            .push((small(a, "side sets")?, small(b, "side sets")?));
    }
    for p in pairs("parents")? {
        let p = below(&p, n, "parents")?;
        m.parents.insert(p[0], p[1]);
    }
    for name in s.names() {
        let Some((kind, id)) = name.split_once('/') else {
            continue;
        };
        if kind == "integers" {
            continue;
        }
        let id: i32 = id.parse().map_err(|_| wrong("sets"))?;
        match kind {
            "sides" => {
                let mut set = Vec::new();
                for [e, k] in pairs(name)? {
                    let e = below(&[e], n, "side sets")?[0];
                    let k = below(&[k], m.types[e as usize].n_sides(), "side sets")?[0];
                    set.push((e, k as u8));
                }
                m.side_sets.insert(id, set);
            }
            "nodes" => {
                let set = below(s.ints(name)?, m.nodes.len(), "node sets")?;
                m.node_sets.insert(id, set);
            }
            "block" => {
                m.block_names.insert(id, s.text(name)?.to_string());
            }
            "boundary" => {
                m.boundary_names.insert(id, s.text(name)?.to_string());
            }
            _ => return Err(wrong("sets")),
        }
    }
    Ok(m)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_mesh::{Box3, generate};

    #[test]
    fn stores_and_meshes_round_trip() {
        let b = Box3 {
            dim: 2,
            n: [60, 50, 0],
            min: [0.0; 3],
            max: [1.0; 3],
            bias: [1.0; 3],
        };
        let mut m = generate(&b, ElemType::Quad9).unwrap();
        m.block_names.insert(0, "inner".into());
        m.node_sets_from_side_sets();
        let k = m.add_integer("pin id");
        m.integers[k].1[7] = 4;
        let mut s = store_mesh(&m);
        assert_eq!(format!("{:?}", mesh_of(&s).unwrap()), format!("{m:?}"));
        s.put_reals("special", [0.1, -0.0, f64::INFINITY, 5e-324]);
        let bytes = s.to_bytes();
        // longer than one block of the archive
        assert!(bytes.len() > 0xffff);
        assert_eq!(Store::from_archive(&pack(&bytes)).unwrap(), s);
        assert_eq!(unpack(&pack(b"")).unwrap(), b"");
        // `cksum -o 3` of the text
        assert_eq!(checksum(b"123456789"), 0xcbf4_3926);
    }

    #[test]
    fn damage_is_noticed() {
        let mut s = Store::default();
        s.put_ints("a", [1, 2]);
        s.put_text("b", "text");
        let good = s.to_bytes();
        for i in 0..good.len() {
            let mut bad = good.clone();
            bad[i] ^= 4;
            assert!(Store::from_bytes(&bad).is_err(), "{i}");
            assert!(Store::from_bytes(&good[..i]).is_err(), "{i}");
        }
        assert!(mesh_of(&s).is_err());
    }
}
