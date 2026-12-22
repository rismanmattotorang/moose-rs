// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Reader and header writer for the classic NetCDF formats CDF-1, CDF-2 and CDF-5.
//!
//! Every length read from a file is checked against the size of the file before it is used, so
//! that a corrupt or hostile file produces an error and not a large allocation.

use mrs_core::{Error, Result};
use std::collections::BTreeMap;

/// Values of a variable or attribute.
#[derive(Clone, Debug, PartialEq)]
pub enum Data {
    Text(Vec<u8>),
    Int(Vec<i64>),
    Real(Vec<f64>),
}

impl Data {
    pub fn ints(&self) -> Vec<i64> {
        match self {
            Self::Int(v) => v.clone(),
            Self::Real(v) => v.iter().map(|&x| x as i64).collect(),
            Self::Text(_) => Vec::new(),
        }
    }
    pub fn reals(&self) -> Vec<f64> {
        match self {
            Self::Real(v) => v.clone(),
            Self::Int(v) => v.iter().map(|&x| x as f64).collect(),
            Self::Text(_) => Vec::new(),
        }
    }
    pub fn text(&self) -> String {
        match self {
            Self::Text(v) => String::from_utf8_lossy(v)
                .trim_end_matches('\0')
                .to_string(),
            _ => String::new(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Var {
    /// Dimension lengths; for record variables the first one is the number of records.
    pub shape: Vec<usize>,
    pub atts: BTreeMap<String, Data>,
    pub data: Data,
}

/// A file read completely into memory.
#[derive(Clone, Debug, Default)]
pub struct File {
    pub dims: BTreeMap<String, usize>,
    pub atts: BTreeMap<String, Data>,
    pub vars: BTreeMap<String, Var>,
}

fn bad(m: impl std::fmt::Display) -> Error {
    Error::io(format!("not a valid classic NetCDF file: {m}"))
}

struct Reader<'a> {
    b: &'a [u8],
    at: usize,
    /// Counts are 64-bit (CDF-5) and offsets are 64-bit (CDF-2, CDF-5).
    wide: bool,
    long_offsets: bool,
}

impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self.at.checked_add(n).filter(|&e| e <= self.b.len());
        let end = end.ok_or_else(|| bad("unexpected end of file"))?;
        let s = &self.b[self.at..end];
        self.at = end;
        Ok(s)
    }
    fn u32(&mut self) -> Result<u32> {
        let s = self.take(4)?;
        Ok(u32::from_be_bytes([s[0], s[1], s[2], s[3]]))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok((u64::from(self.u32()?) << 32) | u64::from(self.u32()?))
    }
    fn count(&mut self) -> Result<usize> {
        let n = if self.wide {
            self.u64()?
        } else {
            u64::from(self.u32()?)
        };
        usize::try_from(n).map_err(|_| bad("count out of range"))
    }
    /// A count of items that take at least `min` bytes each in the rest of the file.
    fn items(&mut self, min: usize) -> Result<usize> {
        let n = self.count()?;
        if n > (self.b.len() - self.at) / min {
            return Err(bad("list longer than the file"));
        }
        Ok(n)
    }
    fn name(&mut self) -> Result<String> {
        let n = self.count()?;
        let s = String::from_utf8_lossy(self.take(n)?).into_owned();
        self.take(n.wrapping_neg() % 4)?;
        Ok(s)
    }
    /// Tag and length of a list; an absent list has zero for both.
    fn list(&mut self, tag: u32, min: usize) -> Result<usize> {
        let t = self.u32()?;
        let n = self.items(min)?;
        if t == tag || (t == 0 && n == 0) {
            Ok(n)
        } else {
            Err(bad(format!("unexpected tag {t}")))
        }
    }
    fn atts(&mut self) -> Result<BTreeMap<String, Data>> {
        let n = self.list(12, 12)?;
        (0..n)
            .map(|_| {
                let name = self.name()?;
                let t = self.u32()?;
                let len = self.count()?;
                let bytes = len
                    .checked_mul(size(t)?)
                    .ok_or_else(|| bad("attribute too long"))?;
                let d = decode(t, self.take(bytes)?);
                self.take(bytes.wrapping_neg() % 4)?;
                Ok((name, d))
            })
            .collect()
    }
}

fn size(t: u32) -> Result<usize> {
    Ok(match t {
        1 | 2 | 7 => 1,
        3 | 8 => 2,
        4 | 5 | 9 => 4,
        6 | 10 | 11 => 8,
        _ => return Err(bad(format!("unknown type {t}"))),
    })
}

fn decode(t: u32, b: &[u8]) -> Data {
    fn each<const N: usize, T>(b: &[u8], f: impl Fn([u8; N]) -> T) -> Vec<T> {
        b.as_chunks::<N>().0.iter().map(|c| f(*c)).collect()
    }
    match t {
        2 => Data::Text(b.to_vec()),
        1 => Data::Int(b.iter().map(|&x| i64::from(x as i8)).collect()),
        7 => Data::Int(b.iter().map(|&x| i64::from(x)).collect()),
        3 => Data::Int(each(b, |c| i64::from(i16::from_be_bytes(c)))),
        8 => Data::Int(each(b, |c| i64::from(u16::from_be_bytes(c)))),
        4 => Data::Int(each(b, |c| i64::from(i32::from_be_bytes(c)))),
        9 => Data::Int(each(b, |c| i64::from(u32::from_be_bytes(c)))),
        5 => Data::Real(each(b, |c| f64::from(f32::from_be_bytes(c)))),
        6 => Data::Real(each(b, f64::from_be_bytes)),
        10 => Data::Int(each(b, i64::from_be_bytes)),
        _ => Data::Int(each(b, |c| u64::from_be_bytes(c) as i64)),
    }
}

impl File {
    pub fn read(path: &std::path::Path) -> Result<Self> {
        let b = std::fs::read(path)
            .map_err(|e| Error::io(format!("Unable to open file \"{}\". Check to make sure that it exists and that you have read permission. ({e})", path.display())))?;
        if b.starts_with(b"version https://git-lfs") {
            return Err(Error::io(format!(
                "{} appears to be a Git-LFS pointer. Make sure you have \"git-lfs\" installed so that you may pull this file.",
                path.display()
            )));
        }
        Self::parse(&b).map_err(|e| Error::io(format!("{}: {}", path.display(), e.message)))
    }

    pub fn parse(b: &[u8]) -> Result<Self> {
        if b.starts_with(b"\x89HDF") {
            return Err(Error::not_ported(
                "NetCDF-4 (HDF5) files are not ported yet",
            ));
        }
        let version = match b.get(..4) {
            Some([b'C', b'D', b'F', v @ (1 | 2 | 5)]) => *v,
            _ => return Err(bad("wrong magic number")),
        };
        let mut r = Reader {
            b,
            at: 4,
            wide: version == 5,
            long_offsets: version != 1,
        };
        let n_rec = r.count()?;
        let n_dims = r.list(10, 8)?;
        let mut dims = Vec::with_capacity(n_dims);
        for _ in 0..n_dims {
            dims.push((r.name()?, r.count()?));
        }
        let atts = r.atts()?;
        let n_vars = r.list(11, 24)?;
        struct Head {
            name: String,
            dims: Vec<usize>,
            atts: BTreeMap<String, Data>,
            ty: u32,
            begin: usize,
        }
        let mut heads = Vec::with_capacity(n_vars);
        for _ in 0..n_vars {
            let name = r.name()?;
            let rank = r.items(4)?;
            let ids = (0..rank)
                .map(|_| {
                    r.count().and_then(|i| {
                        if i < n_dims {
                            Ok(i)
                        } else {
                            Err(bad("dimension id"))
                        }
                    })
                })
                .collect::<Result<Vec<_>>>()?;
            let atts = r.atts()?;
            let ty = r.u32()?;
            r.count()?; // vsize is redundant
            let begin = if r.long_offsets {
                r.u64()?
            } else {
                u64::from(r.u32()?)
            };
            let begin = usize::try_from(begin).map_err(|_| bad("offset"))?;
            heads.push(Head {
                name,
                dims: ids,
                atts,
                ty,
                begin,
            });
        }
        // bytes of one record (or of the whole fixed variable)
        let bytes = |h: &Head, skip: usize| -> Result<usize> {
            h.dims[skip..]
                .iter()
                .try_fold(size(h.ty)?, |a, &d| a.checked_mul(dims[d].1))
                .ok_or_else(|| bad("variable too large"))
        };
        let is_rec = |h: &Head| h.dims.first().is_some_and(|&d| dims[d].1 == 0);
        let recs: Vec<usize> = heads
            .iter()
            .filter(|h| is_rec(h))
            .map(|h| bytes(h, 1))
            .collect::<Result<_>>()?;
        // records are padded to four bytes unless there is a single record variable
        let stride = match recs[..] {
            [one] => one,
            _ => recs
                .iter()
                .try_fold(0usize, |a, &b| {
                    a.checked_add(b.checked_next_multiple_of(4)?)
                })
                .ok_or_else(|| bad("record too large"))?,
        };
        let slice = |start: Option<usize>, n: usize| {
            start
                .and_then(|s| b.get(s..s.checked_add(n)?))
                .ok_or_else(|| bad("variable data beyond the end of the file"))
        };
        let mut vars = BTreeMap::new();
        // variables do not overlap, so together they are not larger than the file
        let mut left = b.len();
        let mut spend = |n: Option<usize>| {
            left = n
                .and_then(|n| left.checked_sub(n))
                .ok_or_else(|| bad("variables larger than the file"))?;
            Ok::<(), Error>(())
        };
        for h in heads {
            let rec = is_rec(&h);
            let mut shape: Vec<usize> = h.dims.iter().map(|&d| dims[d].1).collect();
            let data = if rec {
                shape[0] = n_rec;
                let n = bytes(&h, 1)?;
                spend(n.checked_mul(n_rec))?;
                let mut buf = Vec::new();
                if n > 0 {
                    for k in 0..n_rec {
                        let at = k.checked_mul(stride).and_then(|o| o.checked_add(h.begin));
                        buf.extend_from_slice(slice(at, n)?);
                    }
                }
                decode(h.ty, &buf)
            } else {
                let n = bytes(&h, 0)?;
                spend(Some(n))?;
                decode(h.ty, slice(Some(h.begin), n)?)
            };
            vars.insert(
                h.name,
                Var {
                    shape,
                    atts: h.atts,
                    data,
                },
            );
        }
        let dims = dims
            .into_iter()
            .map(|(n, l)| (n, if l == 0 { n_rec } else { l }))
            .collect();
        Ok(Self { dims, atts, vars })
    }
}

/// Definition of a CDF-2 file to be written: fixed data now, records appended later.
#[derive(Default)]
pub struct Layout {
    dims: Vec<(String, usize)>,
    atts: Vec<(String, Data)>,
    vars: Vec<OutVar>,
}
struct OutVar {
    name: String,
    dims: Vec<usize>,
    att: Option<(String, String)>,
    /// `None` for record variables of doubles.
    data: Option<Data>,
}

impl Layout {
    /// Defines a dimension; length zero is the record dimension.
    pub fn dim(&mut self, name: &str, len: usize) {
        self.dims.push((name.into(), len));
    }
    pub fn att(&mut self, name: &str, data: Data) {
        self.atts.push((name.into(), data));
    }
    /// Defines a variable. Its dimensions must have been defined before.
    pub fn var(&mut self, name: &str, dims: &[&str], data: Option<Data>) {
        let find = |d: &&str| self.dims.iter().position(|(n, _)| n == d);
        let dims = dims.iter().filter_map(find).collect();
        self.vars.push(OutVar {
            name: name.into(),
            dims,
            att: None,
            data,
        });
    }
    /// Text attribute of the variable defined last.
    pub fn var_att(&mut self, name: &str, value: &str) {
        if let Some(v) = self.vars.last_mut() {
            v.att = Some((name.into(), value.into()));
        }
    }
    /// Header and fixed data. Record variables follow in definition order.
    pub fn encode(&self) -> Vec<u8> {
        fn put_name(o: &mut Vec<u8>, s: &str) {
            o.extend((s.len() as u32).to_be_bytes());
            o.extend(s.as_bytes());
            pad(o);
        }
        fn pad(o: &mut Vec<u8>) {
            o.resize(o.len().next_multiple_of(4), 0);
        }
        fn raw(d: &Data) -> (u32, usize, Vec<u8>) {
            match d {
                Data::Text(v) => (2, v.len(), v.clone()),
                Data::Int(v) => (
                    4,
                    v.len(),
                    v.iter().flat_map(|&x| (x as i32).to_be_bytes()).collect(),
                ),
                Data::Real(v) => (6, v.len(), v.iter().flat_map(|x| x.to_be_bytes()).collect()),
            }
        }
        fn put_att(o: &mut Vec<u8>, name: &str, d: &Data) {
            put_name(o, name);
            let (t, n, b) = raw(d);
            o.extend(t.to_be_bytes());
            o.extend((n as u32).to_be_bytes());
            o.extend(b);
            pad(o);
        }
        fn list(o: &mut Vec<u8>, tag: u32, n: usize) {
            o.extend((if n == 0 { 0 } else { tag }).to_be_bytes());
            o.extend((n as u32).to_be_bytes());
        }
        let body: Vec<(u32, Vec<u8>)> = self
            .vars
            .iter()
            .map(|v| match &v.data {
                Some(d) => {
                    let (t, _, mut b) = raw(d);
                    pad(&mut b);
                    (t, b)
                }
                None => (6, Vec::new()),
            })
            .collect();
        let header = |begin: &[u64]| {
            let mut o = b"CDF\x02\0\0\0\0".to_vec();
            list(&mut o, 10, self.dims.len());
            for (n, l) in &self.dims {
                put_name(&mut o, n);
                o.extend((*l as u32).to_be_bytes());
            }
            list(&mut o, 12, self.atts.len());
            for (n, d) in &self.atts {
                put_att(&mut o, n, d);
            }
            list(&mut o, 11, self.vars.len());
            for (i, v) in self.vars.iter().enumerate() {
                put_name(&mut o, &v.name);
                o.extend((v.dims.len() as u32).to_be_bytes());
                v.dims
                    .iter()
                    .for_each(|&d| o.extend((d as u32).to_be_bytes()));
                list(&mut o, 12, v.att.iter().count());
                if let Some((n, t)) = &v.att {
                    put_att(&mut o, n, &Data::Text(t.as_bytes().to_vec()));
                }
                o.extend(body[i].0.to_be_bytes());
                let size = if v.data.is_some() {
                    body[i].1.len()
                } else {
                    self.record_len(v)
                };
                o.extend((size as u32).to_be_bytes());
                o.extend(begin[i].to_be_bytes());
            }
            o
        };
        let mut at = header(&vec![0; self.vars.len()]).len() as u64;
        let mut begin = vec![0; self.vars.len()];
        for records in [false, true] {
            for (i, v) in self
                .vars
                .iter()
                .enumerate()
                .filter(|(_, v)| v.data.is_none() == records)
            {
                begin[i] = at;
                at += if records {
                    self.record_len(v)
                } else {
                    body[i].1.len()
                } as u64;
            }
        }
        let mut o = header(&begin);
        body.iter().for_each(|(_, b)| o.extend(b));
        o
    }
    fn record_len(&self, v: &OutVar) -> usize {
        8 * v.dims[1..]
            .iter()
            .map(|&d| self.dims[d].1)
            .product::<usize>()
    }
}
