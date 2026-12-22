// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Exodus, CSV and console output.

use crate::{Exec, Problem};
use mrs_core::{Error, Result};
use mrs_dof::DofMap;
use mrs_io::{Exodus, Writer, csv};
use std::path::PathBuf;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Exodus,
    Csv,
    /// Table of postprocessors on the terminal.
    Console,
}

/// One output object.
pub struct Output {
    pub name: String,
    pub format: Format,
    /// Path without extension.
    pub base: PathBuf,
    pub on: Exec,
    /// Steps between outputs; the initial state is always written.
    pub interval: usize,
    /// Variables and postprocessors to write (`None` for all) and to leave out.
    pub show: Option<Vec<String>>,
    pub hide: Vec<String>,
    /// Significant digits (CSV).
    pub precision: usize,
    /// Rows shown on the terminal.
    pub max_rows: usize,
    file: Option<ExodusFile>,
    rows: Vec<(f64, Vec<f64>)>,
    last: Option<(Exec, f64)>,
}

struct ExodusFile {
    writer: Writer,
    nodal: Vec<(bool, usize)>,
    elem: Vec<(bool, usize)>,
    /// Elements of each block in file order.
    blocks: Vec<Vec<u32>>,
    truth: Vec<Vec<bool>>,
}

impl Output {
    pub fn new(name: &str, format: Format, base: PathBuf) -> Self {
        Self {
            name: name.into(),
            format,
            base,
            on: Exec(Exec::INITIAL.0 | Exec::TIMESTEP_END.0),
            interval: 1,
            show: None,
            hide: Vec::new(),
            precision: 14,
            max_rows: 15,
            file: None,
            rows: Vec::new(),
            last: None,
        }
    }
    fn shows(&self, name: &str) -> bool {
        self.show
            .as_ref()
            .is_none_or(|s| s.iter().any(|n| n == name))
            && !self.hide.iter().any(|n| n == name)
    }
    fn path(&self) -> PathBuf {
        let mut p = self.base.clone().into_os_string();
        p.push(if self.format == Format::Exodus {
            ".e"
        } else {
            ".csv"
        });
        p.into()
    }
}

impl Problem {
    /// Writes to the outputs scheduled on `flag`.
    pub(crate) fn output(&mut self, flag: Exec) -> Result<()> {
        let mut outs = std::mem::take(&mut self.outputs);
        let mut result = Ok(());
        for o in &mut outs {
            let due = flag != Exec::TIMESTEP_END || self.fields.step.is_multiple_of(o.interval);
            // a final output at a time already written would repeat it
            let again = o.last.is_some_and(|(_, t)| t == self.fields.t) && flag == Exec::FINAL;
            if o.on.has(flag) && due && !again && result.is_ok() {
                o.last = Some((flag, self.fields.t));
                result = match o.format {
                    Format::Exodus => self.write_exodus(o),
                    Format::Csv => self.write_csv(o),
                    Format::Console => {
                        self.write_table(o);
                        Ok(())
                    }
                };
            }
        }
        self.outputs = outs;
        result
    }

    /// Slots of the postprocessors an output writes, by name.
    fn pps_of(&self, o: &Output) -> Vec<usize> {
        let mut v: Vec<usize> = (0..self.pps.len())
            .filter(|&i| {
                let p = &self.pps[i];
                o.shows(&p.name) && (p.outputs.is_empty() || p.outputs.contains(&o.name))
            })
            .collect();
        v.sort_by(|&a, &b| self.pps[a].name.cmp(&self.pps[b].name));
        v
    }

    fn write_csv(&self, o: &mut Output) -> Result<()> {
        let slots = self.pps_of(o);
        if slots.is_empty() {
            return Ok(());
        }
        o.rows.push((
            self.fields.t,
            slots.iter().map(|&i| self.fields.pps[i]).collect(),
        ));
        let mut s = String::from("time");
        for &i in &slots {
            s.push(',');
            s.push_str(&self.pps[i].name);
        }
        for (t, row) in &o.rows {
            s.push('\n');
            s.push_str(&csv::number(*t, o.precision));
            for v in row {
                s.push(',');
                s.push_str(&csv::number(*v, o.precision));
            }
        }
        s.push('\n');
        std::fs::write(o.path(), s)
            .map_err(|e| Error::io(format!("cannot write '{}': {e}", o.path().display())))
    }

    /// Prints the last rows of the postprocessors in the layout of MOOSE.
    fn write_table(&self, o: &mut Output) {
        const WIDTH: usize = 14;
        let slots = self.pps_of(o);
        if slots.is_empty() || !self.console {
            return;
        }
        o.rows.push((
            self.fields.t,
            slots.iter().map(|&i| self.fields.pps[i]).collect(),
        ));
        let names: Vec<&str> = slots.iter().map(|&i| self.pps[i].name.as_str()).collect();
        let width = |n: &str| if n.len() > WIDTH { n.len() + 1 } else { WIDTH };
        let mut s = String::from("\nPostprocessor Values:\n");
        // columns that fit on a terminal line, in groups
        let mut from = 0;
        while from < names.len() {
            let (mut to, mut used) = (from, WIDTH + 4);
            while to < names.len() && (to == from || used + width(names[to]) + 3 < 80) {
                used += width(names[to]) + 3;
                to += 1;
            }
            let group = from..to;
            let rule = group
                .clone()
                .fold(format!("+{}+", "-".repeat(WIDTH + 1)), |r, i| {
                    r + &"-".repeat(width(names[i]) + 1) + "+"
                });
            s += &format!("{rule}\n|{:<WIDTH$} |", " time");
            for i in group.clone() {
                s += &format!(" {:<w$}|", names[i], w = width(names[i]));
            }
            s += &format!("\n{rule}\n");
            let skip = o.rows.len().saturating_sub(o.max_rows);
            if skip > 0 {
                s += &format!(":{:WIDTH$} :", "");
                for i in group.clone() {
                    s += &format!("{:w$} :", "", w = width(names[i]));
                }
                s.push('\n');
            }
            for (t, row) in &o.rows[skip..] {
                s += &format!("|{:>WIDTH$} |", csv::scientific(*t));
                for i in group.clone() {
                    s += &format!("{:>w$} |", csv::scientific(row[i]), w = width(names[i]));
                }
                s.push('\n');
            }
            s += &rule;
            s.push('\n');
            from = to;
        }
        self.say(s);
    }

    fn maps(&self) -> [(&DofMap, &[f64]); 2] {
        [
            (self.asm.dofs(), &self.fields.u),
            (self.asm.aux(), &self.fields.aux),
        ]
    }

    fn write_exodus(&self, o: &mut Output) -> Result<()> {
        let slots = self.pps_of(o);
        if o.file.is_none() {
            o.file = Some(self.create_exodus(o, &slots)?);
        }
        let Some(f) = &mut o.file else { return Ok(()) };
        let mesh = self.asm.mesh();
        let maps = self.maps();
        let nodal: Vec<Vec<f64>> = f
            .nodal
            .iter()
            .map(|&(aux, v)| {
                let (m, x) = maps[usize::from(aux)];
                let mut out = vec![0.0; mesh.n_nodes()];
                let mut d = Vec::new();
                for e in 0..mesh.n_elems() {
                    d.clear();
                    m.elem_dofs(mesh, v, e, &mut d);
                    if d.is_empty() {
                        continue;
                    }
                    let t = mesh.types[e];
                    for (i, &n) in mesh.elem(e).iter().enumerate() {
                        // nodes without a dof (first order on second-order elements) interpolate
                        out[n as usize] = if i < d.len() {
                            x[d[i] as usize]
                        } else {
                            let fe = m.vars[v].fe;
                            let r = t.node_ref(i);
                            (0..d.len())
                                .map(|k| x[d[k] as usize] * mrs_fe::shape(fe, t, k, r).0)
                                .sum()
                        };
                    }
                }
                out
            })
            .collect();
        let mut elem: Vec<Vec<f64>> = Vec::new();
        for (k, &(aux, v)) in f.elem.iter().enumerate() {
            let (m, x) = maps[usize::from(aux)];
            for (b, elems) in f.blocks.iter().enumerate() {
                if !f.truth[k][b] {
                    continue;
                }
                let mut d = Vec::new();
                elem.push(
                    elems
                        .iter()
                        .map(|&e| {
                            d.clear();
                            m.elem_dofs(mesh, v, e as usize, &mut d);
                            x[d[0] as usize]
                        })
                        .collect(),
                );
            }
        }
        let global: Vec<f64> = slots.iter().map(|&i| self.fields.pps[i]).collect();
        f.writer.append(
            self.fields.t,
            nodal.iter().map(|v| &v[..]),
            elem.iter().map(|v| &v[..]),
            &global,
        )
    }

    fn create_exodus(&self, o: &Output, slots: &[usize]) -> Result<ExodusFile> {
        let mesh = self.asm.mesh();
        let (mut x, order) = Exodus::from_mesh(mesh);
        let (mut nodal, mut elem) = (Vec::new(), Vec::new());
        for (aux, (m, _)) in self.maps().into_iter().enumerate() {
            for (v, s) in m.vars.iter().enumerate().filter(|(_, s)| o.shows(&s.name)) {
                if s.fe.is_nodal() {
                    nodal.push((aux == 1, v));
                    x.results.nodal_names.push(s.name.clone());
                } else if s.fe.order == 0 {
                    elem.push((aux == 1, v));
                    x.results.elem_names.push(s.name.clone());
                } else {
                    return Err(Error::not_ported(format!(
                        "Exodus output of the discontinuous variable '{}' of order {} is not ported yet",
                        s.name, s.fe.order
                    )));
                }
            }
        }
        x.results.global_names = slots.iter().map(|&i| self.pps[i].name.clone()).collect();
        let mut blocks = Vec::new();
        let mut at = 0;
        for b in &x.blocks {
            blocks.push(order[at..at + b.n_elems()].to_vec());
            at += b.n_elems();
        }
        if at != mesh.n_elems() {
            return Err(Error::not_ported(
                "Exodus output of blocks with mixed element types is not ported yet",
            ));
        }
        let maps = self.maps();
        let truth: Vec<Vec<bool>> = elem
            .iter()
            .map(|&(aux, v)| {
                x.blocks
                    .iter()
                    .map(|b| maps[usize::from(aux)].0.vars[v].on_block(b.id as i32))
                    .collect()
            })
            .collect();
        let writer = Writer::create(&o.path(), &x, &truth)?;
        Ok(ExodusFile {
            writer,
            nodal,
            elem,
            blocks,
            truth,
        })
    }
}
