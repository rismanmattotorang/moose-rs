// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Exodus, CSV and console output.

use crate::{Exec, Problem};
use mrs_core::{Error, Result};
use mrs_dof::DofMap;
use mrs_io::{Exodus, Writer, csv};
use mrs_objects::Postprocessor;
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Exodus,
    Csv,
    /// Table of postprocessors on the terminal.
    Console,
    /// What can be controlled and what the controls changed, on the terminal.
    Controls,
}

/// One output object.
pub struct Output {
    pub name: String,
    pub format: Format,
    /// Path without extension.
    pub base: PathBuf,
    pub on: Exec,
    /// Steps between outputs, and first and last step and time.
    pub interval: usize,
    pub steps: (usize, usize),
    pub times: (f64, f64),
    /// Least time between outputs.
    pub least_interval: f64,
    /// Times that are always written, and whether only these are.
    pub sync_times: Vec<f64>,
    pub sync_only: bool,
    /// Exodus: keeps only the last state, and shifts the coordinates.
    pub overwrite: bool,
    /// Exodus: every element has its own nodes, and all variables are written at nodes.
    pub discontinuous: bool,
    pub position: [f64; 3],
    /// Variables and postprocessors to write (`None` for all) and to leave out.
    pub show: Option<Vec<String>>,
    pub hide: Vec<String>,
    /// Writes the scalar variables.
    pub scalars: bool,
    /// Significant digits (CSV).
    pub precision: usize,
    /// Controls: forgets the changes once shown, and lists the enabled objects.
    pub controls: [bool; 2],
    /// Separator, time columns and symbolic links (CSV).
    pub delimiter: String,
    pub time_column: bool,
    pub time_data: bool,
    pub links: [bool; 2],
    /// Rows shown on the terminal.
    pub max_rows: usize,
    file: Option<ExodusFile>,
    rows: Vec<(f64, Vec<f64>)>,
    scalar_rows: Vec<(f64, Vec<f64>)>,
    /// Times and steps of the vector postprocessor files.
    vector_times: Vec<(f64, usize)>,
    /// Last file of every vector postprocessor, and the prefix of its names.
    files: Vec<(PathBuf, String)>,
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
            steps: (0, usize::MAX),
            times: (f64::NEG_INFINITY, f64::INFINITY),
            least_interval: 0.0,
            sync_times: Vec::new(),
            sync_only: false,
            overwrite: false,
            discontinuous: false,
            position: [0.0; 3],
            show: None,
            hide: Vec::new(),
            scalars: true,
            controls: [true; 2],
            precision: 14,
            delimiter: ",".into(),
            time_column: true,
            time_data: false,
            links: [false; 2],
            max_rows: 15,
            file: None,
            rows: Vec::new(),
            scalar_rows: Vec::new(),
            vector_times: Vec::new(),
            files: Vec::new(),
            last: None,
        }
    }
    /// `Output::onInterval`.
    fn due(&self, t: f64, step: usize) -> bool {
        const TOL: f64 = 1e-14;
        let soon = (self.last).is_some_and(|(_, l)| t > l && l + self.least_interval > t + TOL);
        (self.times.0..=self.times.1).contains(&t)
            && (self.steps.0..=self.steps.1).contains(&step)
            && step.is_multiple_of(self.interval)
            && !self.sync_only
            && !soon
            || self.sync_times.iter().any(|s| (s - t).abs() < TOL)
    }
    fn shows(&self, name: &str) -> bool {
        self.show
            .as_ref()
            .is_none_or(|s| s.iter().any(|n| n == name))
            && !self.hide.iter().any(|n| n == name)
    }
    fn link_final(&self) -> Result<()> {
        if self.links[1] {
            for (file, prefix) in &self.files {
                link(file, &format!("{prefix}_FINAL.csv"))?;
            }
        }
        Ok(())
    }
    pub fn path(&self) -> PathBuf {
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
            let due = flag == Exec::FINAL || o.due(self.fields.t, self.fields.step);
            // a final output at a time already written would repeat it
            let again = o.last.is_some_and(|(_, t)| t == self.fields.t) && flag == Exec::FINAL;
            if again && result.is_ok() {
                result = o.link_final();
            }
            if o.on.has(flag) && due && !again && result.is_ok() {
                o.last = Some((flag, self.fields.t));
                result = match o.format {
                    Format::Exodus => self.write_exodus(o),
                    Format::Csv => self.write_csv(o).and_then(|()| self.write_vectors(o, flag)),
                    Format::Console => {
                        if flag == Exec::FINAL {
                            println!("\nFINAL:");
                        }
                        self.write_tables(o);
                        Ok(())
                    }
                    Format::Controls => {
                        if let Some(s) = &mut self.steer {
                            println!("{}", s.report(flag, o.controls[0], o.controls[1]));
                        }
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
                !matches!(p.obj, Postprocessor::User(_))
                    && o.shows(&p.name)
                    && (p.outputs.is_empty() || p.outputs.contains(&o.name))
            })
            .collect();
        v.sort_by(|&a, &b| self.pps[a].name.cmp(&self.pps[b].name));
        v
    }

    /// Names and values of the scalar variables an output writes, by name.
    fn scalars_of(&self, o: &Output) -> Vec<(String, f64)> {
        let mut out: Vec<(String, f64)> = (self.maps().into_iter())
            .flat_map(|(m, x)| {
                (m.vars.iter().enumerate())
                    .filter(|(_, s)| o.scalars && s.fe.is_scalar() && o.shows(&s.name))
                    .filter_map(|(v, s)| Some((s.name.clone(), x[m.node_dof(v, 0)?])))
                    .collect::<Vec<_>>()
            })
            .collect();
        out.sort_by(|a, b| a.0.cmp(&b.0));
        out
    }

    /// Postprocessors and scalar variables in one list, by name.
    fn globals(&self, o: &Output) -> (Vec<String>, Vec<f64>) {
        let slots = self.pps_of(o);
        let mut all: Vec<(String, f64)> = (slots.iter())
            .map(|&i| (self.pps[i].name.clone(), self.fields.pps[i]))
            .collect();
        all.extend(self.scalars_of(o));
        all.sort_by(|a, b| a.0.cmp(&b.0));
        all.into_iter().unzip()
    }

    fn write_csv(&self, o: &mut Output) -> Result<()> {
        let (names, values) = self.globals(o);
        if names.is_empty() {
            return Ok(());
        }
        o.rows.push((self.fields.t, values));
        let time = o.time_column.then(|| "time".to_string());
        let head: Vec<String> = time.into_iter().chain(names).collect();
        let rows = (o.rows.iter()).map(|(t, row)| {
            let time = o.time_column.then_some(t);
            time.into_iter().chain(row).copied().collect::<Vec<f64>>()
        });
        write_rows(&o.path(), &head, rows, o)
    }

    /// Writes one file per vector postprocessor.
    fn write_vectors(&self, o: &mut Output, flag: Exec) -> Result<()> {
        if o.vector_times.is_empty() {
            // links of an earlier run
            for p in self.pps.iter().filter(|p| p.vector) {
                for end in ["LATEST", "FINAL"] {
                    let old = format!("{}_{}_{end}.csv", o.base.display(), p.name);
                    if Path::new(&old).is_symlink() {
                        let _ = std::fs::remove_file(old);
                    }
                }
            }
        }
        let terms = self.pps.iter().zip(&self.fields.held).filter(|(p, h)| {
            !h.columns.is_empty()
                && p.vector
                && o.shows(&p.name)
                && (p.outputs.is_empty() || p.outputs.contains(&o.name))
        });
        let terms: Vec<_> = terms.collect();
        if terms.is_empty() {
            return Ok(());
        }
        o.vector_times.push((self.fields.t, self.fields.step));
        o.files.clear();
        for (p, h) in terms {
            let prefix = format!("{}_{}", o.base.display(), p.name);
            let step = if p.history {
                String::new()
            } else {
                format!("_{:04}", self.fields.step)
            };
            let file = PathBuf::from(format!("{prefix}{step}.csv"));
            let mut columns: Vec<&(String, Vec<f64>)> = h.columns.iter().collect();
            columns.sort_by(|a, b| a.0.cmp(&b.0));
            let head: Vec<String> = columns.iter().map(|c| c.0.clone()).collect();
            let n = columns.iter().map(|c| c.1.len()).max().unwrap_or(0);
            // short columns are filled with zeros, as upstream
            let row = |i: usize| {
                let cell = |c: &&(String, Vec<f64>)| c.1.get(i).copied().unwrap_or(0.0);
                columns.iter().map(cell).collect::<Vec<_>>()
            };
            write_rows(&file, &head, (0..n).map(row), o)?;
            if o.links[0] {
                link(&file, &format!("{prefix}_LATEST.csv"))?;
            }
            if o.time_data {
                let head = ["time".to_string(), "timestep".to_string()];
                let rows = o.vector_times.iter().map(|&(t, s)| vec![t, s as f64]);
                write_rows(Path::new(&format!("{prefix}_time.csv")), &head, rows, o)?;
            }
            o.files.push((file, prefix));
        }
        if flag == Exec::FINAL {
            o.link_final()?;
        }
        Ok(())
    }

    /// Prints the last rows of the postprocessors and scalar variables in the layout of MOOSE.
    fn write_tables(&self, o: &mut Output) {
        if !self.console {
            return;
        }
        let slots = self.pps_of(o);
        if !slots.is_empty() {
            let values = slots.iter().map(|&i| self.fields.pps[i]).collect();
            o.rows.push((self.fields.t, values));
            let names: Vec<&str> = slots.iter().map(|&i| self.pps[i].name.as_str()).collect();
            self.write_table("Postprocessor Values:", &names, &o.rows, o.max_rows);
        }
        let scalars = self.scalars_of(o);
        if !scalars.is_empty() {
            let values = scalars.iter().map(|s| s.1).collect();
            o.scalar_rows.push((self.fields.t, values));
            let names: Vec<&str> = scalars.iter().map(|s| s.0.as_str()).collect();
            self.write_table(
                "Scalar Variable Values:",
                &names,
                &o.scalar_rows,
                o.max_rows,
            );
        }
    }

    fn write_table(&self, title: &str, names: &[&str], rows: &[(f64, Vec<f64>)], most: usize) {
        const WIDTH: usize = 14;
        let width = |n: &str| if n.len() > WIDTH { n.len() + 1 } else { WIDTH };
        let mut s = format!("\n{title}\n");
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
            let skip = rows.len().saturating_sub(most);
            if skip > 0 {
                s += &format!(":{:WIDTH$} :", "");
                for i in group.clone() {
                    s += &format!("{:w$} :", "", w = width(names[i]));
                }
                s.push('\n');
            }
            for (t, row) in &rows[skip..] {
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
        let (names, global) = self.globals(o);
        if o.file.is_none() || o.overwrite {
            o.file = Some(self.create_exodus(o, names)?);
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
                if o.discontinuous {
                    out.clear();
                    for e in 0..mesh.n_elems() {
                        d.clear();
                        m.elem_dofs(mesh, v, e, &mut d);
                        let (t, fe) = (mesh.types[e], m.vars[v].fe);
                        out.extend((0..t.n_nodes()).map(|i| {
                            (d.iter().enumerate())
                                .map(|(k, &d)| {
                                    x[d as usize] * mrs_fe::shape(fe, t, k, t.node_ref(i)).0
                                })
                                .sum::<f64>()
                        }));
                    }
                    return out;
                }
                if !m.vars[v].fe.is_nodal() {
                    // the average over the elements at the node, with zero where the variable
                    // does not exist, as `EquationSystems::build_parallel_solution_vector` does
                    let mut count = vec![0.0; mesh.n_nodes()];
                    for e in 0..mesh.n_elems() {
                        d.clear();
                        m.elem_dofs(mesh, v, e, &mut d);
                        let (t, fe) = (mesh.types[e], m.vars[v].fe);
                        for (i, &n) in mesh.elem(e).iter().enumerate() {
                            let r = t.node_ref(i);
                            count[n as usize] += 1.0;
                            out[n as usize] += (d.iter().enumerate())
                                .map(|(k, &d)| x[d as usize] * mrs_fe::shape(fe, t, k, r).0)
                                .sum::<f64>();
                        }
                    }
                    out.iter_mut()
                        .zip(&count)
                        .for_each(|(o, c)| *o /= f64::max(*c, 1.0));
                    return out;
                }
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
        f.writer.append(
            self.fields.t,
            nodal.iter().map(|v| &v[..]),
            elem.iter().map(|v| &v[..]),
            &global,
        )
    }

    fn create_exodus(&self, o: &Output, globals: Vec<String>) -> Result<ExodusFile> {
        let mesh = self.asm.mesh();
        let (mut x, order) = if o.discontinuous {
            Exodus::from_mesh(&mesh.torn())
        } else {
            Exodus::from_mesh(mesh)
        };
        for (c, d) in x.coords.iter_mut().zip(o.position) {
            c.iter_mut().for_each(|c| *c += d);
        }
        let (mut nodal, mut elem) = (Vec::new(), Vec::new());
        for (aux, (m, _)) in self.maps().into_iter().enumerate() {
            for (v, s) in m.vars.iter().enumerate().filter(|(_, s)| o.shows(&s.name)) {
                if s.fe.is_scalar() {
                    continue;
                }
                if o.discontinuous || s.fe.is_nodal() || s.fe.order > 0 {
                    nodal.push((aux == 1, v));
                    x.results.nodal_names.push(s.name.clone());
                } else {
                    elem.push((aux == 1, v));
                    x.results.elem_names.push(s.name.clone());
                }
            }
        }
        x.results.global_names = globals;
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

fn write_rows(
    file: &Path,
    head: &[String],
    rows: impl Iterator<Item = Vec<f64>>,
    o: &Output,
) -> Result<()> {
    let mut s = head.join(&o.delimiter);
    for row in rows {
        s.push('\n');
        let row: Vec<String> = row.iter().map(|&v| csv::number(v, o.precision)).collect();
        s.push_str(&row.join(&o.delimiter));
    }
    s.push('\n');
    std::fs::write(file, s)
        .map_err(|e| Error::io(format!("cannot write '{}': {e}", file.display())))
}

/// Makes `name` a symbolic link to a file in the same directory, replacing an older link.
fn link(file: &Path, name: &str) -> Result<()> {
    let name = Path::new(name);
    let fail = |e| Error::io(format!("cannot link '{}': {e}", name.display()));
    if name.is_symlink() {
        std::fs::remove_file(name).map_err(fail)?;
    }
    #[cfg(unix)]
    std::os::unix::fs::symlink(file.file_name().unwrap_or_default(), name).map_err(fail)?;
    #[cfg(not(unix))]
    std::fs::copy(file, name).map_err(fail)?;
    Ok(())
}
