// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[Mesh/BatchMeshGeneratorAction]`: many generators of one class that differ in a few
//! parameters. Each block becomes the input blocks of its generators.

use crate::{Reader, schema};
use mrs_core::{Loc, Result};
use mrs_hit::{Data, Kind, Node};
use mrs_params::{InputParameters, Ty, words};

const TYPES: Ty = Ty::Multi(
    "BOOL REAL SHORT USHORT INT UINT LONG ULONG LONGLONG ULONGLONG DOFIDTYPE BDRYIDTYPE SDIDTYPE STRING SDNAME BDRYNAME MGNAME MFNAME ENUM REALVECTORVALUE POINT",
);

fn declared() -> InputParameters {
    InputParameters::new()
        .req("mesh_generator_type", Ty::Str, "Type of the mesh generator to be batch generated.")
        .req("mesh_name_prefix", Ty::Str, "Prefix name of the meshes to be batch generated.")
        .opt("batch_scalar_input_param_names", Ty::Strs, "Names of the scalar input parameters to be altered.")
        .opt("batch_scalar_input_param_types", TYPES, "Types of the scalar input parameters to be altered in each generator of the batch.")
        .opt("batch_scalar_input_param_values", Ty::Str, "Values of the scalar input parameters to be assigned.")
        .opt("batch_vector_input_param_names", Ty::Strs, "Name of the vector input parameters to be altered.")
        .opt("batch_vector_input_param_types", TYPES, "Type of the vector input parameters to be altered.")
        .opt("batch_vector_input_param_values", Ty::Str, "Values of the vector input parameters to be assigned.")
        .def("multi_batch_params_method", Ty::Enum("corresponding cartesian_product"), "cartesian_product", "Method to generate multiple batch parameters.")
        .opt("fixed_scalar_input_param_names", Ty::Strs, "Names of the input parameters to be fixed.")
        .opt("fixed_scalar_input_param_types", TYPES, "Types of the input parameters to be fixed.")
        .opt("fixed_scalar_input_param_values", Ty::Strs, "Values of the input parameters to be fixed.")
        .opt("fixed_vector_input_param_names", Ty::Strs, "Names of the input vector parameters to be fixed.")
        .opt("fixed_vector_input_param_types", TYPES, "Types of the input vector parameters to be fixed.")
        .opt("fixed_vector_input_param_values", Ty::Str, "Values of the input vector parameters to be fixed.")
        .def("use_decomposed_index", Ty::Bool, false, "Whether to use the decomposed index for the mesh name (only effective for the cartesian_product method).")
}

/// Words of the rows between separators; an empty text has no rows, as in MOOSE.
pub(crate) fn rows(text: &str, separator: char) -> Vec<Vec<String>> {
    match text.trim() {
        "" => Vec::new(),
        t => t.split(separator).map(words).collect(),
    }
}

/// Joins the coordinates of points to one value each.
fn values(p: &InputParameters, what: &str, kind: &str, raw: &[String]) -> Result<Vec<String>> {
    if !["POINT", "REALVECTORVALUE"].contains(&kind) {
        return Ok(raw.to_vec());
    }
    if !raw.len().is_multiple_of(3) {
        return Err(mixed(p, what));
    }
    Ok(raw.chunks(3).map(|c| c.join(" ")).collect())
}

fn mixed(p: &InputParameters, what: &str) -> mrs_core::Error {
    p.err(&format!("{what}_values"), format_args!("This parameter must have a size that is consistent with {what}_names. Note that each REALVECTORVALUE or POINT type parameter must be represented as 3 separate values instead of 1."))
}

/// Whether a parameter may be given as `kind`; the kinds of integers are not told apart.
fn fits(ty: Ty, kind: &str, vector: bool) -> bool {
    match (ty, vector) {
        (Ty::Real, false) => kind == "REAL",
        (Ty::Bool, false) | (Ty::Bools, true) => kind == "BOOL",
        (Ty::Point, false) => ["POINT", "REALVECTORVALUE"].contains(&kind),
        (Ty::Enum(_), false) | (Ty::Multi(_), true) => kind == "ENUM",
        (Ty::Reals, true) => ["REAL", "POINT", "REALVECTORVALUE"].contains(&kind),
        (Ty::Int | Ty::Uint, false) | (Ty::Ints, true) => {
            kind.ends_with("INT")
                || kind.ends_with("LONG")
                || kind.ends_with("SHORT")
                || kind.ends_with("IDTYPE")
        }
        (Ty::Str, false) | (Ty::Strs, true) => kind == "STRING" || kind.ends_with("NAME"),
        _ => false,
    }
}

/// Name of a parameter and the values it takes.
type Varied = Vec<(String, Vec<String>)>;

/// Checks one group of parameters. `raw` holds the words of each value of each parameter.
fn group(
    p: &InputParameters,
    target: &InputParameters,
    what: &str,
    vector: bool,
    raw: impl FnOnce(&[String]) -> Result<Vec<Vec<String>>>,
) -> Result<Varied> {
    let param = |s: &str| format!("{what}_{s}");
    let names = p.strs(&param("names"));
    let kinds: Vec<String> = (p.strs(&param("types")).iter())
        .map(|k| k.to_uppercase())
        .collect();
    let same = |other: &str, n: usize| {
        if n == names.len() {
            return Ok(());
        }
        let (a, b) = (param("names"), param(other));
        Err(p.err(
            &a,
            format_args!(
                "Vector parameters '{a}' (size {}) and '{b}' (size {n}) must be the same size",
                names.len()
            ),
        ))
    };
    same("types", kinds.len())?;
    let all = raw(&kinds)?;
    same("values", all.len())?;
    for (n, kind) in names.iter().zip(&kinds) {
        let d = target.decls().iter().find(|d| d.name == n);
        if let Some(d) = d.filter(|d| !d.unported && !d.inert && !fits(d.ty, kind, vector)) {
            return Err(p.err(
                &param("names"),
                format_args!(
                    "the input parameter, {n}, has the wrong type. It should be {:?}.",
                    d.ty
                ),
            ));
        }
    }
    Ok(names.into_iter().zip(all).collect())
}

pub(crate) fn field(name: &str, value: &str, loc: &Loc) -> Node {
    Node {
        data: Data::Field {
            name: name.to_string(),
            value: format!("'{value}'"),
            kind: Kind::Str,
            overrides: false,
            value_col: 0,
        },
        loc: loc.clone(),
        children: Vec::new(),
    }
}

/// The generators of all batches in the block.
pub(crate) fn expand(r: &Reader, block: &Node) -> Result<Vec<Node>> {
    let mut out = Vec::new();
    for b in r.active(block)? {
        let mut p = declared();
        p.class = "BatchMeshGeneratorAction".into();
        r.read(
            &mut p,
            b,
            &format!("Mesh/BatchMeshGeneratorAction/{}", b.name()),
        )?;
        batch(&p, b, &mut out)?;
    }
    Ok(out)
}

fn batch(p: &InputParameters, b: &Node, out: &mut Vec<Node>) -> Result<()> {
    let class = p.str("mesh_generator_type")?;
    let target = schema::schema(&class).ok_or_else(|| {
        mrs_params::unknown_object(&class, "Mesh", p.loc_of("mesh_generator_type"))
    })?;
    let text = |param: &str| p.get(param).unwrap_or_default().to_string();

    let what = "fixed_scalar_input_param";
    let mut fixed = group(p, &target, what, false, |kinds| {
        let raw = p.strs("fixed_scalar_input_param_values");
        let size = |k: &String| {
            if k == "POINT" || k == "REALVECTORVALUE" {
                3
            } else {
                1
            }
        };
        if kinds.iter().any(|k| size(k) == 3) {
            if kinds.iter().map(size).sum::<usize>() != raw.len() {
                return Err(mixed(p, what));
            }
            let mut rest = raw.iter().cloned();
            let take = |k| vec![rest.by_ref().take(size(k)).collect::<Vec<_>>().join(" ")];
            return Ok(kinds.iter().map(take).collect());
        }
        Ok(raw.into_iter().map(|v| vec![v]).collect())
    })?;
    // rows of values, with the coordinates of points joined
    let table = |what: &str, kinds: &[String]| -> Result<Vec<Vec<String>>> {
        let raw = rows(&text(&format!("{what}_values")), ';');
        let kind = |i: usize| kinds.get(i).map_or("", String::as_str);
        let raw = raw.iter().enumerate();
        raw.map(|(i, v)| values(p, what, kind(i), v)).collect()
    };
    let what = "fixed_vector_input_param";
    fixed.extend(group(p, &target, what, true, |kinds| {
        let all = table(what, kinds)?;
        Ok(all.into_iter().map(|v| vec![v.join(" ")]).collect())
    })?);
    let what = "batch_scalar_input_param";
    let mut varied = group(p, &target, what, false, |kinds| table(what, kinds))?;
    let scalars = varied.len();
    let what = "batch_vector_input_param";
    varied.extend(group(p, &target, what, true, |kinds| {
        let all = text("batch_vector_input_param_values");
        if all.trim().is_empty() {
            return Ok(Vec::new());
        }
        let mut out = Vec::new();
        for (i, v) in all.split('|').enumerate() {
            let kind = kinds.get(i).map_or("", String::as_str);
            let one = |w: &Vec<String>| Ok(values(p, what, kind, w)?.join(" "));
            out.push(rows(v, ';').iter().map(one).collect::<Result<_>>()?);
        }
        Ok(out)
    })?);

    if varied.is_empty() {
        return Err(p.obj_err(format_args!("BatchMeshGeneratorAction: {}, batch_scalar_input_param_names and batch_vector_input_param_names cannot be empty at the same time.", p.name)));
    }
    if let Some(i) = varied.iter().position(|v| v.1.is_empty()) {
        let kind = if i < scalars { "scalar" } else { "vector" };
        let param = format!("batch_{kind}_input_param_values");
        return Err(p.err(&param, "this parameter cannot contain empty elements."));
    }
    let product = p.option("multi_batch_params_method")? == "CARTESIAN_PRODUCT";
    let decomposed = p.bool("use_decomposed_index")?;
    let sizes: Vec<usize> = varied.iter().map(|v| v.1.len()).collect();
    if !product && sizes.iter().any(|&n| n != sizes[0]) {
        return Err(p.obj_err(format_args!("BatchMeshGeneratorAction: {}, elements of batch_scalar_input_param_values and batch_vector_input_param_values must have the same size in corresponding mode.", p.name)));
    }
    if decomposed && !product {
        return Err(p.err(
            "use_decomposed_index",
            "Decomposed index cannot be used with the corresponding method.",
        ));
    }
    let count = if product {
        sizes.iter().product()
    } else {
        sizes[0]
    };
    let prefix = p.str("mesh_name_prefix")?;
    for i in 0..count {
        // the first parameter changes fastest
        let mut rest = i;
        let mut at = Vec::new();
        for &n in &sizes {
            at.push(if product { rest % n } else { i });
            rest /= n;
        }
        let name = match decomposed {
            true => at.iter().fold(prefix.clone(), |n, k| format!("{n}_{k}")),
            false => format!("{prefix}_{i}"),
        };
        let mut children = vec![field("type", &class, &b.loc)];
        let changing = varied.iter().zip(at).map(|((n, v), k)| (n, &v[k]));
        let all = changing.chain(fixed.iter().map(|(n, v)| (n, &v[0])));
        children.extend(all.map(|(n, v)| field(n, v, &b.loc)));
        out.push(Node {
            data: Data::Section { name },
            loc: b.loc.clone(),
            children,
        });
    }
    Ok(())
}
