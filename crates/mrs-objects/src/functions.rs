// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Functions of time and position, ported from `framework/src/functions`.

use crate::build::{Base, Build, Builder, Class};
use crate::{Ctx, PpRef};
use mrs_ad::{Dual, Scalar};
use mrs_core::Result;
use mrs_expr::Expr;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};
use std::sync::Arc;

pub trait Function: Send + Sync {
    fn value(&self, c: &Ctx, p: &Point) -> f64;
    fn gradient(&self, _c: &Ctx, _p: &Point) -> Point {
        [0.0; 3]
    }
    fn time_derivative(&self, _c: &Ctx, _p: &Point) -> f64 {
        0.0
    }
    fn vector_value(&self, _c: &Ctx, _p: &Point) -> Point {
        [0.0; 3]
    }
    /// Abscissae of a tabulated function.
    fn knots(&self) -> &[f64] {
        &[]
    }
    /// Straight lines between the abscissae.
    fn is_linear_table(&self) -> bool {
        false
    }
}
pub type FunctionRef = Arc<dyn Function>;
type R = Result<FunctionRef>;

/// `ConstantFunction`, and numbers written where a function is expected.
pub struct Constant(pub f64);
impl Function for Constant {
    fn value(&self, _: &Ctx, _: &Point) -> f64 {
        self.0
    }
}

/// Value of a named symbol in a parsed function.
enum Symbol {
    Pp(PpRef),
    Function(FunctionRef),
    /// A value that chained controls pass on.
    Chain(usize),
    /// A scalar unknown, or a scalar auxiliary variable (1), by its position.
    Scalar(usize, usize),
}
fn scalar(c: &Ctx, system: usize, i: usize) -> f64 {
    c.scalars[system].get(i).copied().unwrap_or(0.0)
}

/// `ParsedFunction`: an interpreted expression of x, y, z, t and named symbols.
struct Parsed {
    expr: Expr,
    symbols: Vec<Symbol>,
}
impl Parsed {
    /// Arguments with derivatives with respect to x, y, z and t.
    fn duals(&self, c: &Ctx, p: &Point) -> Vec<Dual<4>> {
        let mut a: Vec<Dual<4>> = (0..3).map(|k| Dual::seed(p[k], k, 1.0)).collect();
        a.push(Dual::seed(c.t, 3, 1.0));
        a.extend(self.symbols.iter().map(|s| match s {
            Symbol::Pp(r) => Dual::cst(r.get(c)),
            Symbol::Chain(i) => Dual::cst(c.chain[*i]),
            Symbol::Scalar(s, i) => Dual::cst(scalar(c, *s, *i)),
            Symbol::Function(f) => {
                let g = f.gradient(c, p);
                Dual {
                    v: f.value(c, p),
                    d: [g[0], g[1], g[2], f.time_derivative(c, p)],
                }
            }
        }));
        a
    }
}
impl Function for Parsed {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        const INLINE: usize = 12;
        let mut a = [0.0; INLINE];
        a[..4].copy_from_slice(&[p[0], p[1], p[2], c.t]);
        let of = |s: &Symbol| match s {
            Symbol::Pp(r) => r.get(c),
            Symbol::Chain(i) => c.chain[*i],
            Symbol::Scalar(s, i) => scalar(c, *s, *i),
            Symbol::Function(f) => f.value(c, p),
        };
        let n = 4 + self.symbols.len();
        if n <= INLINE {
            for (a, s) in a[4..].iter_mut().zip(&self.symbols) {
                *a = of(s);
            }
            return self.expr.eval(&a[..n]);
        }
        let mut v = a[..4].to_vec();
        v.extend(self.symbols.iter().map(of));
        self.expr.eval(&v)
    }
    fn gradient(&self, c: &Ctx, p: &Point) -> Point {
        let r = self.expr.eval(&self.duals(c, p));
        [r.d[0], r.d[1], r.d[2]]
    }
    fn time_derivative(&self, c: &Ctx, p: &Point) -> f64 {
        self.expr.eval(&self.duals(c, p)).d[3]
    }
}

/// A function written directly as an expression where a function name is expected.
pub fn inline_function(text: &str) -> Option<FunctionRef> {
    let expr = Expr::parse(text, &["x", "y", "z", "t"]).ok()?;
    Some(Arc::new(Parsed {
        expr,
        symbols: Vec::new(),
    }))
}

fn p_symbols() -> InputParameters {
    InputParameters::new()
        .opt("symbol_names", Ty::Strs, "Symbols (excluding t,x,y,z) that are bound to the values provided by the corresponding items in the symbol_values vector.")
        .opt("symbol_values", Ty::Strs, "Constant numeric values, postprocessor names, function names, and scalar variables corresponding to the symbols in symbol_names.")
}

/// Names and values of the user-defined symbols.
fn symbols(b: &mut Build) -> Result<(Vec<String>, Vec<Symbol>)> {
    let (names, values) = (b.p.strs("symbol_names"), b.p.strs("symbol_values"));
    if names.len() != values.len() {
        return Err(b.p.obj_err(
            "Number of symbol_names must match the number of symbol_values for a ParsedFunction!",
        ));
    }
    let mut out = Vec::new();
    for (n, v) in names.iter().zip(&values) {
        if ["x", "y", "z", "t"].contains(&n.as_str()) {
            return Err(b.p.err(
                "symbol_names",
                "The variables \"x, y, z, and t\" in the ParsedFunction are pre-declared for use and must not be declared in \"symbol_names\"",
            ));
        }
        if b.p.class == "ParsedChainControl" {
            out.push(chain_symbol(b, v)?);
            continue;
        }
        out.push(if let Ok(r) = b.pp_named("symbol_values", v) {
            Symbol::Pp(r)
        } else if let Some(f) = b.env.functions.get(v) {
            Symbol::Function(f.clone())
        } else if let Some((s, i)) = b.scalar_position(v) {
            Symbol::Scalar(s, i)
        } else if b.is_variable(v) {
            return Err(b.p.obj_err(format_args!(
                "The only variables supported by ParsedFunction are scalar variables, and var '{v}' is not scalar."
            )));
        } else {
            return Err(b.p.err(
                "symbol_values",
                format_args!(
                    "No postprocessor, scalar variable, or function with the name '{v}' found. Unable to convert '{v}' to type double"
                ),
            ));
        });
    }
    Ok((names, out))
}

/// `ChainControlParsedFunctionWrapper::initializeFunctionInputs`
fn chain_symbol(b: &Build, v: &str) -> Result<Symbol> {
    if let Some(i) = b.env.chain.iter().position(|c| c.0 == v) {
        return Ok(Symbol::Chain(i));
    }
    if let Some((s, i)) = b.scalar_position(v) {
        return Ok(Symbol::Scalar(s, i));
    }
    if let Some(f) = b.env.functions.get(v) {
        return Ok(Symbol::Function(f.clone()));
    }
    match v.parse() {
        Ok(x) => Ok(Symbol::Pp(PpRef::Const(x))),
        Err(_) => Err(b.p.obj_err(format_args!("Invalid 'symbol_values' entry '{v}'. Valid entries:\n  - chain control data values (bool or Real)\n  - function names\n  - scalar variable names\n  - constant values"))),
    }
}

/// The function of a `ParsedChainControl`, with the values of other controls that it reads.
pub fn chain_function(b: &mut Build) -> Result<(FunctionRef, Vec<usize>)> {
    let f = parse(b, "expression")?;
    let of = |s: &Symbol| match s {
        Symbol::Chain(i) => Some(*i),
        _ => None,
    };
    let reads = f.symbols.iter().filter_map(of).collect();
    Ok((Arc::new(f), reads))
}

fn parse(b: &mut Build, param: &str) -> Result<Parsed> {
    let (names, symbols) = symbols(b)?;
    let mut vars = vec!["x", "y", "z", "t"];
    vars.extend(names.iter().map(String::as_str));
    let text = b.p.str(param)?;
    if text.contains(['"', '\'']) {
        return Err(b.p.err(
            param,
            "The expression in ParsedFunction contains quotes (\") which cannot be properly parsed",
        ));
    }
    let expr = Expr::parse(&text, &vars).map_err(|e| {
        b.p.err(param, format_args!("Invalid function: {text}\n{e}"))
    })?;
    Ok(Parsed { expr, symbols })
}

fn p_parsed() -> InputParameters {
    p_symbols().req("expression", Ty::Str, "The user defined function.")
}
fn parsed(b: &mut Build) -> R {
    Ok(Arc::new(parse(b, "expression")?))
}

/// `ParsedGradFunction`: value and gradient given separately.
struct ParsedGrad {
    f: Parsed,
    g: [Parsed; 3],
}
impl Function for ParsedGrad {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.f.value(c, p)
    }
    fn gradient(&self, c: &Ctx, p: &Point) -> Point {
        [0, 1, 2].map(|k| self.g[k].value(c, p))
    }
}
fn p_parsed_grad() -> InputParameters {
    p_symbols()
        .def("expression", Ty::Str, "0", "User defined function.")
        .opt("value", Ty::Str, "Deprecated name of 'expression'.")
        .def(
            "grad_x",
            Ty::Str,
            "0",
            "Partial derivative with respect to x.",
        )
        .def(
            "grad_y",
            Ty::Str,
            "0",
            "Partial derivative with respect to y.",
        )
        .def(
            "grad_z",
            Ty::Str,
            "0",
            "Partial derivative with respect to z.",
        )
}
fn parsed_grad(b: &mut Build) -> R {
    let f = parse(
        b,
        if b.p.is_set("value") {
            "value"
        } else {
            "expression"
        },
    )?;
    let g = [
        parse(b, "grad_x")?,
        parse(b, "grad_y")?,
        parse(b, "grad_z")?,
    ];
    Ok(Arc::new(ParsedGrad { f, g }))
}

/// `ParsedVectorFunction`.
struct ParsedVector([Parsed; 3]);
impl Function for ParsedVector {
    fn value(&self, _: &Ctx, _: &Point) -> f64 {
        0.0
    }
    fn vector_value(&self, c: &Ctx, p: &Point) -> Point {
        [0, 1, 2].map(|k| self.0[k].value(c, p))
    }
}
fn p_parsed_vector() -> InputParameters {
    p_symbols()
        .def("expression_x", Ty::Str, "0", "x-component of function.")
        .def("expression_y", Ty::Str, "0", "y-component of function.")
        .def("expression_z", Ty::Str, "0", "z-component of function.")
        .unported(&["curl_x", "curl_y", "curl_z", "div"])
}
fn parsed_vector(b: &mut Build) -> R {
    Ok(Arc::new(ParsedVector([
        parse(b, "expression_x")?,
        parse(b, "expression_y")?,
        parse(b, "expression_z")?,
    ])))
}

fn p_constant() -> InputParameters {
    InputParameters::new().def("value", Ty::Real, 0.0, "The constant value")
}
fn constant(b: &mut Build) -> R {
    Ok(Arc::new(Constant(b.p.real("value")?)))
}

/// Tabulated data shared by the piecewise functions.
struct Table {
    x: Vec<f64>,
    y: Vec<f64>,
    axis: Option<usize>,
    scale: f64,
}
impl Table {
    fn arg(&self, c: &Ctx, p: &Point) -> f64 {
        self.axis.map_or(c.t, |a| p[a])
    }
}

fn p_table() -> InputParameters {
    InputParameters::new()
        .opt(
            "axis",
            Ty::Enum("x=0 y=1 z=2"),
            "The axis used (x, y, or z) if this is to be a function of position",
        )
        .opt(
            "xy_data",
            Ty::Reals,
            "All function data, supplied in abscissa, ordinate pairs",
        )
        .opt("x", Ty::Reals, "The abscissa values")
        .opt("y", Ty::Reals, "The ordinate values")
        .opt("data_file", Ty::Str, "File holding CSV data")
        .def(
            "x_index_in_file",
            Ty::Uint,
            0,
            "The abscissa index in the data file",
        )
        .def(
            "y_index_in_file",
            Ty::Uint,
            1,
            "The ordinate index in the data file",
        )
        .opt(
            "x_title",
            Ty::Str,
            "The title of the column/row containing the x data in the data file",
        )
        .opt(
            "y_title",
            Ty::Str,
            "The title of the column/row containing the y data in the data file",
        )
        .def(
            "xy_in_file_only",
            Ty::Bool,
            true,
            "If the data file only contains abscissa and ordinate data",
        )
        .def(
            "format",
            Ty::Enum("columns=0 rows=1"),
            "rows",
            "Format of csv data file that is in either in columns or rows",
        )
        .def(
            "scale_factor",
            Ty::Real,
            1.0,
            "Scale factor to be applied to the output values",
        )
        .opt(
            "x_keys",
            Ty::Strs,
            "Ordered vector of keys in the JSON tree to obtain the abscissa",
        )
        .opt(
            "y_keys",
            Ty::Strs,
            "Ordered vector of keys in the JSON tree to obtain the ordinate",
        )
        .unported(&["json_uo"])
}

fn table(b: &Build) -> Result<Table> {
    let p = b.p;
    let set = |n| p.is_set(n);
    let err = |m: &str| Err(p.obj_err(m));
    let xy = set("x") || set("y");
    if u8::from(set("data_file")) + u8::from(xy) + u8::from(set("xy_data")) > 1 {
        return err(
            "Either 'data_file' or 'json_uo' or 'x' and 'y' or 'xy_data' must be specified exclusively.",
        );
    }
    if set("x") != set("y") {
        return err(
            "Both 'x' and 'y' parameters or neither (for another input method) must be specified",
        );
    }
    let file_only = [
        "x_index_in_file",
        "y_index_in_file",
        "x_title",
        "y_title",
        "xy_in_file_only",
        "format",
    ];
    if !set("data_file") && file_only.iter().any(|n| set(n)) {
        return err(
            "A parameter was passed for an option using data from a CSV file but the 'data_file' parameter has not been set. This is not allowed. Please check the parameter groups in the documentation for the list of parameters for each data input method.",
        );
    }
    if set("x_keys") || set("y_keys") {
        return err(
            "A parameter was passed for a JSON input option but the 'json_uo' parameter has not been set. This is not allowed. Please check the parameter groups in the documentation for the list of parameters for each data input method.",
        );
    }
    let (x, y) = if set("data_file") {
        table_file(b)?
    } else if xy {
        (p.reals("x")?, p.reals("y")?)
    } else if set("xy_data") {
        let v = p.reals("xy_data")?;
        if v.len() % 2 != 0 {
            return err(&format!(
                "In {}: Length of data provided in 'xy_data' must be a multiple of 2.",
                p.name
            ));
        }
        (
            v.iter().step_by(2).copied().collect(),
            v.iter().skip(1).step_by(2).copied().collect(),
        )
    } else {
        return err("Unknown X-Y data source. Are you missing a parameter? Did you misspell one?");
    };
    if x.len() != y.len() {
        return err(&format!(
            "In {}: Lengths of x and y data do not match.",
            p.name
        ));
    }
    if x.is_empty() {
        return err("The table has no data.");
    }
    let axis = p
        .get("axis")
        .map(|a| match a.to_ascii_lowercase().as_str() {
            "x" | "0" => 0,
            "y" | "1" => 1,
            _ => 2,
        });
    Ok(Table {
        x,
        y,
        axis,
        scale: p.real("scale_factor")?,
    })
}

/// Reads abscissa and ordinate from a delimited file.
fn table_file(b: &Build) -> Result<(Vec<f64>, Vec<f64>)> {
    let p = b.p;
    let path = p.file("data_file", &b.env.dir, &p.str("data_file")?);
    let text = std::fs::read_to_string(&path).map_err(|e| {
        p.err(
            "data_file",
            format_args!(
                "Unable to open file \"{}\". Check to make sure that it exists and that you have read permission. ({e})",
                path.display()
            ),
        )
    })?;
    let mut header: Vec<String> = Vec::new();
    let mut lines: Vec<Vec<f64>> = Vec::new();
    let by_row = p.option("format")? == "ROWS";
    for l in text
        .lines()
        .map(|l| l.split('#').next().unwrap_or(l).trim())
        .filter(|l| !l.is_empty())
    {
        let cells: Vec<&str> = if l.contains(',') {
            l.split(',')
                .map(str::trim)
                .filter(|c| !c.is_empty())
                .collect()
        } else {
            l.split_whitespace().collect()
        };
        let nums: Vec<Option<f64>> = cells.iter().map(|c| c.parse().ok()).collect();
        match nums.iter().position(Option::is_none) {
            None => lines.push(nums.into_iter().flatten().collect()),
            // a title at the start of a row, or a header line for columns
            Some(0) if by_row && nums[1..].iter().all(Option::is_some) => {
                header.push(cells[0].to_string());
                lines.push(nums.into_iter().flatten().collect());
            }
            Some(_) if !by_row && lines.is_empty() => {
                header = cells.iter().map(|c| c.to_string()).collect();
            }
            _ => {
                return Err(p.err(
                    "data_file",
                    format_args!("cannot read the line '{l}' as numbers"),
                ));
            }
        }
    }
    let data: Vec<Vec<f64>> = if by_row {
        lines
    } else {
        let n = lines.iter().map(Vec::len).min().unwrap_or(0);
        (0..n)
            .map(|j| lines.iter().map(|l| l[j]).collect())
            .collect()
    };
    let of = if by_row { "rows" } else { "columns" };
    let pick = |title: &str, index: &str| -> Result<Vec<f64>> {
        let i = if p.is_set(title) {
            let t = p.str(title)?;
            header
                .iter()
                .position(|h| *h == t)
                .ok_or_else(|| p.err(title, format_args!("no row or column is named '{t}'")))?
        } else {
            p.uint(index)?
        };
        data.get(i).cloned().ok_or_else(|| {
            let name = p.get("data_file").unwrap_or_default();
            p.err(
                index,
                format_args!(
                    "Index out-of-range of the available data in '{name}', which contains {} {of} of data.",
                    data.len()
                ),
            )
        })
    };
    let only_two = p.bool("xy_in_file_only")? && !p.is_set("x_title") && !p.is_set("y_title");
    if only_two && data.len() > 2 {
        return Err(p.obj_err(format_args!(
            "In {}: Read more than two {of} of data from file '{}'.  Did you mean to use \"format = {}\" or set \"xy_in_file_only\" to false?",
            p.name,
            p.str("data_file")?,
            if by_row { "columns" } else { "rows" }
        )));
    }
    if !p.is_set("x_title")
        && !p.is_set("y_title")
        && p.uint("x_index_in_file")? == p.uint("y_index_in_file")?
        && p.uint("x_index_in_file")? < data.len()
    {
        return Err(p.obj_err(format_args!(
            "In {}: 'x_index_in_file' and 'y_index_in_file' are set to the same value.",
            p.name
        )));
    }
    Ok((
        pick("x_title", "x_index_in_file")?,
        pick("y_title", "y_index_in_file")?,
    ))
}

/// `PiecewiseLinear`.
struct Linear {
    t: Table,
    extrap: bool,
}
impl Linear {
    /// Value and slope at `s`.
    fn sample(&self, s: f64) -> (f64, f64) {
        let (x, y, n) = (&self.t.x, &self.t.y, self.t.x.len());
        if n == 1 {
            return (y[0], 0.0);
        }
        let i = if s < x[0] {
            if !self.extrap {
                return (y[0], 0.0);
            }
            0
        } else if s >= x[n - 1] {
            if !self.extrap {
                return (y[n - 1], 0.0);
            }
            n - 2
        } else {
            x.partition_point(|&v| v <= s) - 1
        };
        let k = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
        (y[i] + k * (s - x[i]), k)
    }
}
impl Function for Linear {
    fn is_linear_table(&self) -> bool {
        true
    }
    fn knots(&self) -> &[f64] {
        &self.t.x
    }
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.t.scale * self.sample(self.t.arg(c, p)).0
    }
    fn gradient(&self, _: &Ctx, p: &Point) -> Point {
        let mut g = [0.0; 3];
        if let Some(a) = self.t.axis {
            g[a] = self.t.scale * self.sample(p[a]).1;
        }
        g
    }
    fn time_derivative(&self, c: &Ctx, _: &Point) -> f64 {
        if self.t.axis.is_some() {
            0.0
        } else {
            self.t.scale * self.sample(c.t).1
        }
    }
}
fn p_linear() -> InputParameters {
    p_table().def(
        "extrap",
        Ty::Bool,
        false,
        "If true, extrapolates when sample point is outside of abscissa range",
    )
}
fn linear(b: &mut Build) -> R {
    let t = table(b)?;
    if let Some(i) = t.x.windows(2).position(|w| w[0] >= w[1]) {
        return Err(b.p.obj_err(format_args!(
            "x-values are not strictly increasing: x[{i}]: {} x[{}]: {}",
            t.x[i],
            i + 1,
            t.x[i + 1]
        )));
    }
    Ok(Arc::new(Linear {
        t,
        extrap: b.p.bool("extrap")?,
    }))
}

/// `PiecewiseConstant`.
struct Step {
    t: Table,
    right: bool,
    /// Sign of the tolerance applied to the interval ends.
    side: f64,
}
impl Function for Step {
    fn knots(&self) -> &[f64] {
        &self.t.x
    }
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        let (x, y) = (&self.t.x, &self.t.y);
        let s = self.t.arg(c, p);
        let sign = |v: f64| {
            if v > 0.0 {
                1.0
            } else if v < 0.0 {
                -1.0
            } else {
                0.0
            }
        };
        let end = |i: usize| (1.0 + self.side * 1e-14 * sign(x[i])) * x[i];
        let n = x.len();
        let v = if s < end(0) {
            y[0]
        } else if s > end(n - 1) {
            y[n - 1]
        } else {
            (1..n)
                .find(|&i| s < end(i))
                .map_or(0.0, |i| y[if self.right { i } else { i - 1 }])
        };
        self.t.scale * v
    }
}
fn p_step() -> InputParameters {
    p_table().def(
        "direction",
        Ty::Enum("LEFT RIGHT LEFT_INCLUSIVE RIGHT_INCLUSIVE"),
        "LEFT",
        "Direction to look to find value: LEFT RIGHT LEFT_INCLUSIVE RIGHT_INCLUSIVE",
    )
}
fn step(b: &mut Build) -> R {
    let d = b.p.option("direction")?;
    Ok(Arc::new(Step {
        t: table(b)?,
        right: d.starts_with("RIGHT"),
        side: if d == "LEFT" || d == "RIGHT_INCLUSIVE" {
            1.0
        } else {
            -1.0
        },
    }))
}

/// `LinearCombinationFunction` and `CompositeFunction`.
struct Combine {
    f: Vec<(FunctionRef, f64)>,
    scale: f64,
    product: bool,
}
impl Function for Combine {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        if self.product {
            self.f
                .iter()
                .fold(self.scale, |s, (f, _)| s * f.value(c, p))
        } else {
            self.f.iter().map(|(f, w)| f.value(c, p) * w).sum()
        }
    }
    fn gradient(&self, c: &Ctx, p: &Point) -> Point {
        let mut g = [0.0; 3];
        if !self.product {
            for (f, w) in &self.f {
                let h = f.gradient(c, p);
                (0..3).for_each(|k| g[k] += w * h[k]);
            }
        }
        g
    }
    fn vector_value(&self, c: &Ctx, p: &Point) -> Point {
        let mut g = [0.0; 3];
        if !self.product {
            for (f, w) in &self.f {
                let h = f.vector_value(c, p);
                (0..3).for_each(|k| g[k] += w * h[k]);
            }
        }
        g
    }
}
fn p_combination() -> InputParameters {
    InputParameters::new()
        .req(
            "functions",
            Ty::Strs,
            "This function will return Sum_over_i(w_i * functions_i)",
        )
        .req(
            "w",
            Ty::Reals,
            "This function will return Sum_over_i(w_i * functions_i)",
        )
}
fn combination(b: &mut Build) -> R {
    let (names, w) = (b.p.strs("functions"), b.p.reals("w")?);
    if names.len() != w.len() {
        return Err(b.p.err(
            "functions",
            "Vector parameters functions(size: ".to_string()
                + &format!(
                    "{}) and w(size: {}) are of different lengths",
                    names.len(),
                    w.len()
                ),
        ));
    }
    if names.contains(&b.p.name) {
        return Err(b.p.err(
            "functions",
            "A LinearCombinationFunction must not reference itself",
        ));
    }
    let f = names
        .iter()
        .map(|n| b.function_named("functions", n))
        .collect::<Result<Vec<_>>>()?;
    Ok(Arc::new(Combine {
        f: f.into_iter().zip(w).collect(),
        scale: 1.0,
        product: false,
    }))
}
fn p_composite() -> InputParameters {
    InputParameters::new()
        .opt(
            "functions",
            Ty::Strs,
            "The functions to be multiplied together.",
        )
        .def(
            "scale_factor",
            Ty::Real,
            1.0,
            "Scale factor to be applied to the ordinate values",
        )
}
fn composite(b: &mut Build) -> R {
    let names = b.p.strs("functions");
    if names.is_empty() {
        return Err(b
            .p
            .obj_err("A composite function must reference at least one other function"));
    }
    if names.contains(&b.p.name) {
        return Err(b
            .p
            .obj_err("A composite function must not reference itself"));
    }
    let f = names
        .iter()
        .map(|n| Ok((b.function_named("functions", n)?, 1.0)))
        .collect::<Result<Vec<_>>>()?;
    Ok(Arc::new(Combine {
        f,
        scale: b.p.real("scale_factor")?,
        product: true,
    }))
}

/// `PeriodicFunction`.
struct Periodic {
    f: FunctionRef,
    /// Periods in x, y, z and t.
    period: [f64; 4],
}
impl Function for Periodic {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        let q = std::array::from_fn(|k| p[k].rem_euclid(self.period[k]));
        self.f.value(
            &Ctx {
                t: c.t.rem_euclid(self.period[3]),
                ..*c
            },
            &q,
        )
    }
}
fn p_periodic() -> InputParameters {
    let mut p = InputParameters::new().req(
        "base_function",
        Ty::Str,
        "The function used as a basis for the generated periodic function.",
    );
    for (n, r) in [
        ("period_time", "period_time>0"),
        ("period_x", "period_x>0"),
        ("period_y", "period_y>0"),
        ("period_z", "period_z>0"),
    ] {
        p = p
            .def(
                n,
                Ty::Real,
                f64::MAX,
                "The period for repetition of the base function",
            )
            .range(n, r);
    }
    p
}
fn periodic(b: &mut Build) -> R {
    let p = b.p;
    let period = [
        p.real("period_x")?,
        p.real("period_y")?,
        p.real("period_z")?,
        p.real("period_time")?,
    ];
    Ok(Arc::new(Periodic {
        f: b.function("base_function")?,
        period,
    }))
}

const fn f(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Function, p, Builder::Function(b))
}

/// `PiecewiseMultilinear`: linear interpolation on a grid in up to four of x, y, z and t.
struct Grid {
    /// Coordinate (3 for time) and abscissae of every axis.
    axes: Vec<(usize, Vec<f64>)>,
    /// Values, the first axis running fastest.
    values: Vec<f64>,
    epsilon: f64,
}
impl Grid {
    fn sample(&self, t: f64, p: &Point) -> f64 {
        // the cell, and the weight of its upper end, on every axis
        let cell: Vec<(usize, usize, f64)> = (self.axes.iter())
            .map(|(a, x)| {
                let v = if *a == 3 { t } else { p[*a] };
                let n = x.len() - 1;
                if v <= x[0] {
                    (0, 0, 0.0)
                } else if v >= x[n] {
                    (n, n, 0.0)
                } else {
                    let up = x.partition_point(|&g| g < v);
                    let low = if x[up] == v { up } else { up - 1 };
                    let h = x[up] - x[low];
                    (low, up, if h > 0.0 { (v - x[low]) / h } else { 0.0 })
                }
            })
            .collect();
        let mut sum = 0.0;
        for corner in 0..1usize << cell.len() {
            let (mut weight, mut at, mut step) = (1.0, 0, 1);
            for (k, (low, up, w)) in cell.iter().enumerate() {
                let upper = corner >> k & 1 == 1;
                weight *= if upper { *w } else { 1.0 - w };
                at += step * if upper { up } else { low };
                step *= self.axes[k].1.len();
            }
            if weight != 0.0 {
                sum += weight * self.values[at];
            }
        }
        sum
    }
    fn parse(text: &str) -> std::result::Result<(Vec<(usize, Vec<f64>)>, Vec<f64>), String> {
        let real = |l: &str| -> std::result::Result<Vec<f64>, String> {
            let words = l.split(' ').filter(|w| !w.is_empty());
            let read: std::result::Result<Vec<f64>, _> =
                words.map(|w| w.trim().parse::<f64>()).collect();
            read.map_err(|_| {
                format!("GriddedData: Failed to convert string into Real when reading line {l}")
            })
        };
        let (mut axes, mut values, mut data) = (Vec::new(), Vec::new(), false);
        let mut lines = (text.lines()).filter(|l| !l.is_empty() && !l.starts_with('#'));
        while let Some(l) = lines.next() {
            let axis = ["AXIS X", "AXIS Y", "AXIS Z", "AXIS T"];
            if let Some(a) = axis.iter().position(|n| *n == l) {
                axes.push((a, lines.next().map_or(Ok(Vec::new()), real)?));
                continue;
            }
            if data {
                values.extend(real(l)?);
            }
            data |= l == "DATA";
        }
        if axes.is_empty() {
            return Err("No valid AXIS lines found by GriddedData".into());
        }
        if let Some(i) = axes.iter().position(|a| a.1.is_empty()) {
            return Err(format!("Axis {i} in your GriddedData has zero size"));
        }
        let n = (axes.iter()).fold(1usize, |n, a| n.saturating_mul(a.1.len()));
        if n != values.len() {
            return Err(format!(
                "According to AXIS statements in GriddedData, number of data points is {n} but {} function values were read from file",
                values.len()
            ));
        }
        for (i, (_, x)) in axes.iter().enumerate() {
            if let Some(w) = x.windows(2).find(|w| !(w[0] < w[1])) {
                return Err(format!(
                    "PiecewiseMultiInterpolation needs monotonically-increasing axis data.  Axis {i} contains non-monotonicity at value {}",
                    w[1]
                ));
            }
        }
        let mut names: Vec<usize> = axes.iter().map(|a| a.0).collect();
        names.sort_unstable();
        if names.windows(2).any(|w| w[0] == w[1]) {
            return Err("PiecewiseMultiInterpolation needs the AXES to be independent.  Check the AXIS lines in your data file.".into());
        }
        Ok((axes, values))
    }
}
impl Function for Grid {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.sample(c.t, p)
    }
    fn gradient(&self, c: &Ctx, p: &Point) -> Point {
        let mut g = [0.0; 3];
        for &(a, _) in self.axes.iter().filter(|a| a.0 < 3) {
            let mut q = *p;
            q[a] += self.epsilon;
            g[a] = (self.sample(c.t, &q) - self.sample(c.t, p)) / self.epsilon;
        }
        g
    }
    fn time_derivative(&self, c: &Ctx, p: &Point) -> f64 {
        (self.sample(c.t + self.epsilon, p) - self.sample(c.t, p)) / self.epsilon
    }
}
fn p_grid() -> InputParameters {
    InputParameters::new()
        .opt(
            "data_file",
            Ty::Str,
            "File holding data for use with PiecewiseMultiInterpolation.",
        )
        .def(
            "epsilon",
            Ty::Real,
            1e-12,
            "Finite differencing parameter for gradient and time derivative",
        )
}
fn grid(b: &mut Build) -> R {
    let name = b.p.str("data_file")?;
    let text = std::fs::read_to_string(b.p.file("data_file", &b.env.dir, &name)).map_err(|_| {
        b.p.obj_err(format_args!(
            "Error opening file '{name}' from GriddedData."
        ))
    })?;
    let (axes, values) = Grid::parse(&text).map_err(|e| b.p.obj_err(e))?;
    Ok(Arc::new(Grid {
        axes,
        values,
        epsilon: b.p.real("epsilon")?,
    }))
}

pub(crate) const CLASSES: &[Class] = &[
    f("ParsedFunction", p_parsed, parsed),
    f("ParsedGradFunction", p_parsed_grad, parsed_grad),
    f("ParsedVectorFunction", p_parsed_vector, parsed_vector),
    f("ConstantFunction", p_constant, constant),
    f("PiecewiseLinear", p_linear, linear),
    f("PiecewiseConstant", p_step, step),
    f("LinearCombinationFunction", p_combination, combination),
    f("CompositeFunction", p_composite, composite),
    f("PeriodicFunction", p_periodic, periodic),
    f("PiecewiseMultilinear", p_grid, grid),
];
