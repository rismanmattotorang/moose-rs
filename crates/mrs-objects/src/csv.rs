// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Tables with one row for each element, node, block or cell of a Voronoi tessellation:
//! `PropertyReadFile`, and the function `PiecewiseConstantFromCSV` that reads them.

use crate::aux::none;
use crate::build::{Base, Build, Builder, Class, Env};
use crate::functions::{Function, FunctionRef};
use crate::user::{Held, UserObject, World};
use crate::{Ctx, Postprocessor};
use mrs_core::{Random, Result};
use mrs_fe::ElemLocator;
use mrs_mesh::{Mesh, Point};
use mrs_params::{InputParameters, Ty};
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

/// What a row belongs to.
#[derive(Clone, Copy, Debug, PartialEq)]
enum By {
    Element,
    Node,
    Block,
    Voronoi,
}

/// The settings of a `PropertyReadFile`, which the functions need before it is built. Its data
/// are the columns `data` and `centres` of what it holds, row by row.
pub struct Table {
    p: InputParameters,
    files: Vec<PathBuf>,
    by: By,
    rows: usize,
    /// Numbers in a row that are kept.
    width: usize,
    /// Number of the first block.
    first: i32,
    periodic: bool,
    random: Option<u32>,
    bounds: [Point; 2],
}

/// Rows of a file of numbers separated by commas or blanks.
fn rows(file: &Path) -> std::result::Result<Vec<Vec<f64>>, String> {
    let text = std::fs::read_to_string(file)
        .map_err(|e| format!("Unable to open file \"{}\": {e}", file.display()))?;
    let row = |(k, l): (usize, &str)| {
        l.split([',', ' ', '\t'])
            .filter(|w| !w.is_empty())
            .map(|w| {
                w.trim().parse().map_err(|_| {
                    format!(
                        "Failed to convert '{w}' in line {} of {}",
                        k + 1,
                        file.display()
                    )
                })
            })
            .collect()
    };
    let lines = text.lines().map(str::trim).enumerate();
    lines.filter(|l| !l.1.is_empty()).map(row).collect()
}

impl Table {
    fn new(p: &InputParameters, dir: &Path, mesh: &Mesh) -> Result<Self> {
        let (one, list) = (p.is_set("prop_file_name"), p.is_set("prop_file_names_csv"));
        if one == list {
            return Err(p.err("prop_file_name", "The names of the property files must be provided with either 'prop_file_name' or 'prop_file_names_csv'. Providing both or none is not supported."));
        }
        let from = if list {
            "prop_file_names_csv"
        } else {
            "prop_file_name"
        };
        let mut names = p.strs("prop_file_name");
        if list {
            let file = p.file("prop_file_names_csv", dir, &p.str("prop_file_names_csv")?);
            let text = std::fs::read_to_string(&file).map_err(|e| {
                p.err(
                    "prop_file_names_csv",
                    format_args!("Unable to open file \"{}\": {e}", file.display()),
                )
            })?;
            names = (text.lines())
                .filter_map(|l| l.split(',').next())
                .map(|w| w.trim().to_string())
                .filter(|w| !w.is_empty())
                .collect();
        }
        if names.is_empty() {
            return Err(p.err(
                "prop_file_name",
                "A property file should have been specified.",
            ));
        }
        let random = p.bool("use_random_voronoi")?;
        if !random && p.is_set("rand_seed") {
            return Err(p.err(
                "rand_seed",
                "Random seeds should only be provided if random tesselation is desired",
            ));
        }
        let by = p.option("read_type")?;
        let cells = if p.is_set("ngrain") {
            "ngrain"
        } else {
            "nvoronoi"
        };
        let (by, rows) = match &by[..] {
            "ELEMENT" => (By::Element, mesh.n_elems()),
            "NODE" => (By::Node, mesh.n_nodes()),
            "BLOCK" => (By::Block, p.uint("nblock")?),
            _ => (By::Voronoi, p.uint(cells)?),
        };
        if rows == 0 {
            return Err(if by == By::Block {
                p.err("nblock", "Provide non-zero number of blocks.")
            } else {
                p.err(
                    cells,
                    "Provide non-zero number of voronoi tesselations/grains.",
                )
            });
        }
        let mut bounds = [[f64::MAX; 3], [f64::MIN; 3]];
        for x in &mesh.nodes {
            for k in 0..3 {
                bounds[0][k] = bounds[0][k].min(x[k]);
                bounds[1][k] = bounds[1][k].max(x[k]);
            }
        }
        Ok(Self {
            files: names.iter().map(|n| p.file(from, dir, n)).collect(),
            by,
            rows,
            width: p.uint("nprop")?,
            first: i32::from(!p.bool("use_zero_based_block_indexing")?),
            periodic: p.option("rve_type")? == "PERIODIC",
            random: random
                .then(|| p.uint("rand_seed"))
                .transpose()?
                .map(|s| s as u32),
            bounds,
            p: p.clone(),
        })
    }

    /// Reads file `k` into the columns of `held`; returns a warning.
    fn read(&self, k: usize, held: &mut Held) -> Result<Option<String>> {
        let file = &self.files[k];
        let all = rows(file).map_err(|e| self.p.obj_err(e))?;
        let (n, file) = (self.rows, file.display());
        if all.len() < n {
            let text = format_args!("Data in {file} does not have enough rows for {n} objects.");
            return Err(self.p.obj_err(text));
        }
        let warning = (all.len() > n).then(|| {
            format!("Data size in {file} is larger than {n} objects, some data will not be used.")
        });
        let least = match (self.by, self.random) {
            (By::Voronoi, None) => self.width.max(3),
            _ => self.width,
        };
        if let Some(i) = all[..n].iter().position(|r| r.len() < least) {
            let text = format!("Row {i} in {file} has number of data less than {least}");
            // upstream warns before it looks at the length of the rows
            let text = [warning.unwrap_or_default(), text].join("\n");
            return Err(self.p.obj_err(text));
        }
        let first = |w: usize| {
            all[..n]
                .iter()
                .flat_map(|r| r[..w].iter().copied())
                .collect()
        };
        let mut centres: Vec<f64> = Vec::new();
        if self.by == By::Voronoi {
            if let Some(seed) = self.random {
                let mut r = Random::new(seed);
                let [lo, hi] = &self.bounds;
                centres = (0..3 * n)
                    .map(|i| lo[i % 3] + r.real() * (hi[i % 3] - lo[i % 3]))
                    .collect();
            } else {
                centres = first(3);
            }
        }
        held.set(vec![
            ("data", first(self.width)),
            ("centres", centres),
            ("files_read", vec![k as f64 + 1.0]),
        ]);
        Ok(warning)
    }

    /// The row of the closest centre.
    fn closest(&self, p: &Point, centres: &[f64]) -> usize {
        let [lo, hi] = &self.bounds;
        let along = |k: usize, d: f64| {
            let far = [
                d.abs(),
                (d - hi[k] + lo[k]).abs(),
                (d + hi[k] - lo[k]).abs(),
            ];
            if self.periodic {
                far[0].min(far[1]).min(far[2])
            } else {
                far[0]
            }
        };
        let mut best = (f64::MAX, 0);
        for (i, c) in centres.as_chunks::<3>().0.iter().enumerate() {
            let d = (0..3).map(|k| along(k, c[k] - p[k]).powi(2)).sum();
            if d < best.0 {
                best = (d, i);
            }
        }
        best.1
    }
}

/// Reads the settings of the tables before the objects are built.
pub(crate) fn prepare(p: &InputParameters, env: &mut Env, mesh: &Mesh) -> Result<()> {
    let table = Table::new(p, &env.dir, mesh)?;
    let kind = match table.by {
        By::Element => "element",
        By::Node => "node",
        _ => "",
    };
    if !kind.is_empty() && !mesh.keeps_numbers {
        env.warnings.push(format!(
            "CSV data is sorted by {kind}, but mesh {kind} renumbering is on, be careful!"
        ));
    }
    env.files.tables.insert(p.name.clone(), Arc::new(table));
    Ok(())
}

/// `PropertyReadFile`: reads the next file at every run but the first.
struct Reader {
    table: Arc<Table>,
    first: Held,
}
impl UserObject for Reader {
    fn start(&self) -> Held {
        self.first.clone()
    }
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()> {
        if held.column("ran").is_none() {
            held.columns.push(("ran".into(), Vec::new()));
            return Ok(());
        }
        let next = held.column("files_read").map_or(0, |c| c[0] as usize);
        if next < self.table.files.len() {
            let warning = self.table.read(next, held)?;
            held.columns.push(("ran".into(), Vec::new()));
            if let Some(text) = warning {
                w.warn(&text)?;
            }
        }
        Ok(())
    }
}
fn p_reader() -> InputParameters {
    none()
        .opt("prop_file_name", Ty::Strs, "Name(s) of the property file name. If specifying multiple files, the next file will be read at initialization right before every execution")
        .opt("prop_file_names_csv", Ty::Str, "Name(s) of a CSV file containing the list of the property file names as its first column, with no header.")
        .req("nprop", Ty::Uint, "Number of tabulated property values")
        .def("nvoronoi", Ty::Uint, 0, "Number of voronoi tesselations/grains/nearest neighbor regions")
        .opt("ngrain", Ty::Uint, "Number of grains.")
        .def("nblock", Ty::Uint, 0, "Number of blocks")
        .req("read_type", Ty::Enum("element voronoi block node grain"), "Type of property distribution")
        .def("use_random_voronoi", Ty::Bool, false, "Wether to generate random positions for the Voronoi tesselation")
        .def("rand_seed", Ty::Uint, 2000, "random seed")
        .def("rve_type", Ty::Enum("periodic none"), "none", "Periodic or non-periodic grain distribution: Default is non-periodic")
        .def("use_zero_based_block_indexing", Ty::Bool, true, "Are the blocks numbered starting at zero?")
        .def("force_preaux", Ty::Bool, true, "Forces the UserObject to be executed in PREAUX")
        .def("load_first_file_on_construction", Ty::Bool, true, "Whether to read the first CSV file on construction or on the first execution")
}
fn reader(b: &mut Build) -> Result<Postprocessor> {
    let Some(table) = b.env.files.tables.get(&b.p.name).cloned() else {
        return Err(b.p.obj_err("the table was not prepared"));
    };
    if b.p.is_set("ngrain") {
        b.env.deprecated.push(format!(
            "{}: ngrain is deprecated, use nvoronoi instead",
            b.p.path
        ));
    }
    let mut first = Held::default();
    if b.p.bool("load_first_file_on_construction")?
        && let Some(text) = table.read(0, &mut first)?
    {
        b.env.warnings.push(text);
    }
    Ok(Postprocessor::User(Box::new(Reader { table, first })))
}

/// `PiecewiseConstantFromCSV`. Upstream warns at run time where elements meet; the element with
/// the lowest number gives the value here too, without the warning.
struct FromTable {
    table: Arc<Table>,
    slot: usize,
    column: usize,
    mesh: Arc<Mesh>,
    locator: Option<ElemLocator>,
    /// Upstream's number of every node.
    nodes: Vec<u32>,
    failure: Arc<OnceLock<String>>,
}
impl FromTable {
    fn row(&self, p: &Point, held: &Held) -> std::result::Result<usize, String> {
        let Some(locator) = &self.locator else {
            return Ok(self.table.closest(p, held.column("centres").unwrap_or(&[])));
        };
        let at = format!("(x,y,z)=({}, {}, {})", p[0], p[1], p[2]);
        let mut found = locator.find(&self.mesh, *p, 1e-6);
        if self.table.by == By::Node {
            for (e, coords, _) in found {
                let h = mrs_fe::hmax(&self.mesh, e);
                let near = |x: &Point| (0..3).all(|k| (x[k] - p[k]).abs() <= 1e-6 * h);
                if let Some(k) = coords.iter().position(near) {
                    return Ok(self.nodes[self.mesh.elem(e)[k] as usize] as usize);
                }
            }
            return Err(format!(
                "No node was found at{at} for retrieving nodal data from CSV."
            ));
        }
        let Some((e, ..)) = found.next() else {
            return Err(format!(
                "No element located at {at} to search in element or block sorted CSV values"
            ));
        };
        if self.table.by == By::Element {
            return Ok(e);
        }
        let (block, n) = (self.mesh.subdomain[e], self.table.rows);
        (usize::try_from(block - self.table.first).ok())
            .filter(|&r| r < n)
            .ok_or_else(|| format!("Element block id {block} greater than than total number of blocks in mesh: {n}. Blocks should be numbered consecutively, starting from 0."))
    }
}
impl Function for FromTable {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        let row = c.held.get(self.slot).ok_or_else(String::new);
        let value = row.and_then(|held| {
            let r = self.row(p, held)?;
            let data = held.column("data").unwrap_or(&[]);
            data.get(r * self.table.width + self.column)
                .copied()
                .ok_or_else(|| "The file with the data has not been read yet.".to_string())
        });
        value.unwrap_or_else(|e| {
            self.failure.get_or_init(|| e);
            f64::NAN
        })
    }
}
fn p_function() -> InputParameters {
    none()
        .req("read_prop_user_object", Ty::Str, "The PropertyReadFile GeneralUserObject to read element specific property values from file")
        .req("column_number", Ty::Uint, "The column number (0-indexing) for the desired data in the CSV")
        .req("read_type", Ty::Enum("element voronoi block node"), "Organization of data in the CSV file")
}
fn function(b: &mut Build) -> Result<FunctionRef> {
    const UO: &str = "read_prop_user_object";
    let name = b.p.str(UO)?;
    let (Some(table), Some((slot, _))) =
        (b.env.files.tables.get(&name).cloned(), b.user_slot(&name))
    else {
        let text = format_args!("Unable to find user object with name '{name}'");
        return Err(b.p.err(UO, text));
    };
    let by = match &b.p.option("read_type")?[..] {
        "ELEMENT" => By::Element,
        "NODE" => By::Node,
        "BLOCK" => By::Block,
        _ => By::Voronoi,
    };
    let column = b.p.uint("column_number")?;
    if column < b.env.dim && by == By::Voronoi {
        b.env.warnings.push(format!("{}: The column requested in the function is likely to just be containing point coordinates", b.p.path));
    }
    if by != table.by {
        return Err(b.p.err(
            "read_type",
            "The PropertyReadFile UO should have the same read_type parameter.",
        ));
    }
    if column >= table.width {
        return Err(b.p.err(
            "column_number",
            format_args!(
                "Column number {column} greater than total number of properties {}",
                table.width
            ),
        ));
    }
    let Some(mesh) = b.env.mesh.clone() else {
        return Err(b.p.obj_err("the mesh is not known yet"));
    };
    Ok(Arc::new(FromTable {
        locator: (by != By::Voronoi).then(|| ElemLocator::new(&mesh)),
        nodes: if by == By::Node {
            mesh.renumbered_nodes()
        } else {
            Vec::new()
        },
        table,
        slot,
        column,
        mesh,
        failure: b.env.failure.clone(),
    }))
}

pub(crate) const TABLE: &str = "PropertyReadFile";
pub(crate) const CLASSES: &[Class] = &[
    Class::new(
        TABLE,
        Base::UserObject,
        p_reader,
        Builder::Postprocessor(reader),
    ),
    Class::new(
        "PiecewiseConstantFromCSV",
        Base::Function,
        p_function,
        Builder::Function(function),
    ),
];
