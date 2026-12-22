// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Surfaces of triangles in STL files, as text and binary (libMesh's `STLIO`).

use mrs_core::{Error, Result};
use mrs_mesh::{ElemType, Mesh, Point};
use std::collections::HashMap;

/// Length of the header and the number of triangles, and of a triangle, in binary files.
const HEAD: usize = 84;
const TRIANGLE: usize = 50;

/// Collects triangles; vertices with the same coordinates become one node.
struct Surface {
    mesh: Mesh,
    known: HashMap<[u64; 3], u32>,
}

impl Surface {
    fn node(&mut self, x: Point) -> Result<u32> {
        if x.iter().any(|x| !x.is_finite()) {
            return Err(Error::io("STL file: a coordinate is not a finite number"));
        }
        // negative zero equals zero
        let key = x.map(|x| (x + 0.0).to_bits());
        let next = self.mesh.nodes.len() as u32;
        let n = *self.known.entry(key).or_insert(next);
        if n == next {
            self.mesh.nodes.push(x);
        }
        Ok(n)
    }
    fn add(&mut self, corners: [u32; 3]) {
        self.mesh.add_elem(ElemType::Tri3, &corners, 0);
    }
}

/// Reads the contents of an STL file.
pub fn read(bytes: &[u8]) -> Result<Mesh> {
    let first = bytes.iter().position(|b| *b != b' ').unwrap_or(0);
    let mut s = Surface {
        mesh: Mesh::new(2),
        known: HashMap::new(),
    };
    if bytes[first..].starts_with(b"solid") {
        text(bytes, &mut s)?;
    } else {
        binary(bytes, &mut s)?;
    }
    if s.mesh.n_elems() == 0 {
        return Err(Error::io("STL file: there are no triangles"));
    }
    Ok(s.mesh)
}

fn text(bytes: &[u8], s: &mut Surface) -> Result<()> {
    let (mut started, mut facet) = (false, false);
    let mut vertices: Option<Vec<u32>> = None;
    for (i, line) in bytes.split(|b| *b == b'\n').enumerate() {
        let fail = |text: &str| Err(Error::io(format!("STL file, line {}: {text}", i + 1)));
        let ascii = |b: &u8| matches!(b, b' '..=b'~' | b'\r');
        let line = match std::str::from_utf8(line) {
            Ok(l) if line.iter().all(ascii) => l,
            _ => return fail("Found non-ASCII character"),
        };
        let words: Vec<&str> = line.split_whitespace().collect();
        match words[..] {
            ["solid", ..] if started => {
                return fail("Found two 'solid' lines starting the same STL file?");
            }
            ["solid", ..] => started = true,
            ["facet", ..] if facet => {
                return fail("Found a repeated 'facet' line with no 'endfacet' between them.");
            }
            ["facet", ..] => facet = true,
            ["endfacet", ..] | ["end", "facet", ..] => {
                if !facet {
                    return fail("Found an 'endfacet' line with no matching 'facet'.");
                }
                facet = false;
            }
            ["outer", "loop", ..] => {
                if !facet {
                    return fail("Found an 'outer loop' line with no matching 'facet'.");
                }
                if vertices.is_some() {
                    return fail(
                        "Found a repeated 'outer loop' line with no 'endloop' between them.",
                    );
                }
                vertices = Some(Vec::new());
            }
            ["vertex", x, y, z, ..] => {
                let Some(v) = &mut vertices else {
                    return fail("Found a 'vertex' line with no matching 'loop'.");
                };
                if v.len() > 2 {
                    return fail("Found more than 3 vertices in a loop; STLIO only supports Tri3.");
                }
                let mut at = [0.0; 3];
                for (at, word) in at.iter_mut().zip([x, y, z]) {
                    let Ok(x) = word.parse() else {
                        return fail("a coordinate is not a number");
                    };
                    *at = x;
                }
                v.push(s.node(at)?);
            }
            ["endloop", ..] | ["end", "loop", ..] => {
                let Some(v) = vertices.take() else {
                    return fail("Found an 'endloop' line with no matching 'loop'.");
                };
                let Ok(corners) = v[..].try_into() else {
                    return fail("Found an 'endloop' line without 3 vertices in 'loop'.");
                };
                s.add(corners);
            }
            _ => {}
        }
    }
    if facet || vertices.is_some() {
        return Err(Error::io("STL file ended without ending a facet first."));
    }
    Ok(())
}

fn binary(bytes: &[u8], s: &mut Surface) -> Result<()> {
    let count = bytes.get(80..HEAD).and_then(|b| b.try_into().ok());
    let n = u32::from_le_bytes(count.ok_or_else(|| Error::io("STL file: no header"))?) as usize;
    let Some(body) = bytes[HEAD..].get(..n.saturating_mul(TRIANGLE)) else {
        return Err(Error::io(format!(
            "Not enough data for {n} STL triangles in {} bytes.",
            bytes.len()
        )));
    };
    for t in body.chunks_exact(TRIANGLE) {
        // the normal comes first and does not count
        let number = |i: usize| {
            let at = 12 + 4 * i;
            f64::from(f32::from_le_bytes([t[at], t[at + 1], t[at + 2], t[at + 3]]))
        };
        let mut corners = [0; 3];
        for (k, c) in corners.iter_mut().enumerate() {
            *c = s.node([number(3 * k), number(3 * k + 1), number(3 * k + 2)])?;
        }
        s.add(corners);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const X: [Point; 4] = [
        [0.0; 3],
        [1.0, 0.0, 0.0],
        [0.0, 1.5, 0.0],
        [0.0, -0.0, 2e-3],
    ];
    const FACES: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]];

    /// The same surface as text and binary.
    #[test]
    fn both_kinds() {
        let mut t = "solid a b\n".to_string();
        let mut b = vec![b'x'; 80];
        b.extend(4u32.to_le_bytes());
        for f in FACES {
            t += " facet normal 0 0 1\r\n outer loop\n";
            b.extend([0; 12]);
            for [x, y, z] in f.map(|i| X[i]) {
                t += &format!("  vertex {x} {y:e} {z}\n");
                b.extend([x, y, z].iter().flat_map(|x| (*x as f32).to_le_bytes()));
            }
            t += " endloop\n end facet\n";
            b.extend([0; 2]);
        }
        t += "endsolid a b\n";
        let (t, b) = (read(t.as_bytes()).unwrap(), read(&b).unwrap());
        assert_eq!((t.n_nodes(), t.n_elems()), (4, 4));
        assert_eq!(t.conn, b.conn);
        assert_eq!(t.conn[..6], [0, 1, 2, 0, 2, 3]);
        assert!((b.nodes[3][2] - 2e-3).abs() < 1e-9);
    }

    #[test]
    fn errors() {
        for (text, message) in [
            ("solid\nouter loop", "no matching 'facet'"),
            ("solid\nfacet\nfacet", "repeated 'facet'"),
            (
                "solid\nfacet\nouter loop\nvertex 0 0 0\nendloop",
                "without 3 vertices",
            ),
            ("solid\nfacet\nouter loop\nvertex 0 0 z", "not a number"),
            (
                "solid\nfacet\nouter loop\nvertex 0 0 inf",
                "not a finite number",
            ),
            ("solid\nvertex 0 0 0", "no matching 'loop'"),
            ("solid\nfacet", "without ending a facet"),
            ("solid\nendsolid", "no triangles"),
            ("binary", "no header"),
        ] {
            let e = read(text.as_bytes()).unwrap_err().to_string();
            assert!(e.contains(message), "{text}: {e}");
        }
    }
}
