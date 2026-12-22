// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Data attached to a mesh: `AddMetaDataGenerator`, and `TestMeshMetaData` of the test
//! application, which checks what `add_meta_data_generator/meshmetadata_assign.i` attaches.

use mrs_core::{Error, Result};
use mrs_mesh::Mesh;
use mrs_params::{InputParameters, Ty};

pub(crate) const CLASSES: [&str; 2] = ["AddMetaDataGenerator", "TestMeshMetaData"];

/// Prefix of the parameters, type of the names and of single values, and what they are.
type Row = (&'static str, &'static str, &'static str, Ty, &'static str);
const SINGLE: [Row; 7] = [
    (
        "real",
        "real_scalar_metadata_names",
        "real_scalar_metadata_values",
        Ty::Reals,
        "real scalar",
    ),
    (
        "uint",
        "uint_scalar_metadata_names",
        "uint_scalar_metadata_values",
        Ty::Ints,
        "unsigned integer scalar",
    ),
    (
        "int",
        "int_scalar_metadata_names",
        "int_scalar_metadata_values",
        Ty::Ints,
        "integer scalar",
    ),
    (
        "dof_id_type",
        "dof_id_type_scalar_metadata_names",
        "dof_id_type_scalar_metadata_values",
        Ty::Ints,
        "dof_id_type scalar",
    ),
    (
        "subdomain_id_type",
        "subdomain_id_type_scalar_metadata_names",
        "subdomain_id_type_scalar_metadata_values",
        Ty::Ints,
        "subdomain_id_type scalar",
    ),
    (
        "boolean",
        "boolean_scalar_metadata_names",
        "boolean_scalar_metadata_values",
        Ty::Bools,
        "boolean scalar",
    ),
    (
        "point",
        "point_scalar_metadata_names",
        "point_scalar_metadata_values",
        Ty::Reals,
        "point scalar",
    ),
];
const LISTS: [Row; 6] = [
    (
        "real",
        "real_vector_metadata_names",
        "real_vector_metadata_values",
        Ty::Str,
        "real vector",
    ),
    (
        "uint",
        "uint_vector_metadata_names",
        "uint_vector_metadata_values",
        Ty::Str,
        "unsigned integer vector",
    ),
    (
        "int",
        "int_vector_metadata_names",
        "int_vector_metadata_values",
        Ty::Str,
        "integer vector",
    ),
    (
        "dof_id_type",
        "dof_id_type_vector_metadata_names",
        "dof_id_type_vector_metadata_values",
        Ty::Str,
        "dof_id_type vector",
    ),
    (
        "subdomain_id_type",
        "subdomain_id_type_vector_metadata_names",
        "subdomain_id_type_vector_metadata_values",
        Ty::Str,
        "subdomain_id_type vector",
    ),
    (
        "point",
        "point_vector_metadata_names",
        "point_vector_metadata_values",
        Ty::Str,
        "Point vector",
    ),
];

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let p = InputParameters::new();
    match class {
        "AddMetaDataGenerator" => {
            let mut p = p.opt("input", Ty::Str, "The mesh we want to modify");
            for (_, names, values, ty, _) in SINGLE.into_iter().chain(LISTS) {
                p = (p.def(
                    names,
                    Ty::Strs,
                    "",
                    "Names of the mesh metadata of this type.",
                ))
                .def(values, ty, "", "Values of the mesh metadata of this type.");
            }
            Some(p)
        }
        "TestMeshMetaData" => Some(p.req("input", Ty::Str, "The mesh we want to modify")),
        _ => None,
    }
}

pub(crate) fn run(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    if p.class == "TestMeshMetaData" {
        return expect(m);
    }
    if !p.is_set("input") {
        return Err(p.err("input", "Input was not specified"));
    }
    for (row, list) in (SINGLE.iter().map(|r| (r, false))).chain(LISTS.iter().map(|r| (r, true))) {
        let (kind, names, values, ty, _) = row;
        let of = |n: &str| n.trim_end_matches("_metadata_names").to_string();
        let given = p.strs(names);
        if given.windows(2).any(|w| w[0] == w[1]) {
            return Err(p.err(names, "Elements of this parameter must be unique."));
        }
        let text = p.get(values).unwrap_or_default();
        let words = |t: &str| t.split_whitespace().map(String::from).collect::<Vec<_>>();
        let point = *kind == "point";
        let rows: Vec<Vec<String>> = if list {
            text.split(';')
                .map(words)
                .filter(|r| !r.is_empty())
                .collect()
        } else {
            let one = if point { 3 } else { 1 };
            words(text).chunks(one).map(<[_]>::to_vec).collect()
        };
        if rows.len() != given.len() {
            let text = format_args!(
                "Length of this parameter must be the same as that of {}_metadata_names",
                of(names)
            );
            return Err(p.err(values, text));
        }
        for (name, row) in given.into_iter().zip(rows) {
            let good = |w: &String| match (*kind, ty) {
                (_, Ty::Bools) => true,
                ("real" | "point", _) => w.parse::<f64>().is_ok(),
                ("int", _) => w.parse::<i32>().is_ok(),
                _ => w.parse::<u32>().is_ok(),
            };
            if !row.iter().all(good) || point && row.len() % 3 != 0 {
                let text = format_args!("invalid value of '{name}': '{}'", row.join(" "));
                return Err(p.err(values, text));
            }
            let value = (kind.to_string(), row.join(" "));
            if m.data.insert(name.clone(), value).is_some() {
                let text = format_args!("the mesh has a property '{name}' already");
                return Err(p.err(names, text));
            }
        }
    }
    Ok(())
}

/// What the test application expects.
fn expect(m: &Mesh) -> Result<()> {
    const ALL: [(&str, &str, &str); 27] = [
        ("rs_1", "real", "1.234"),
        ("rs_2", "real", "12.34"),
        ("uis_1", "uint", "1234"),
        ("is_1", "int", "-1234"),
        ("is_2", "int", "4321"),
        ("is_3", "int", "-5678"),
        ("ds_1", "dof_id_type", "12"),
        ("ds_2", "dof_id_type", "123"),
        ("ss_1", "subdomain_id_type", "21"),
        ("ss_2", "subdomain_id_type", "321"),
        ("bs_1", "boolean", "false"),
        ("bs_2", "boolean", "true"),
        ("bs_3", "boolean", "false"),
        ("ps_1", "point", "1.0 -2.0 3.5"),
        ("ps_2", "point", "-2.0 3.0 -1.5"),
        ("rv_1", "real", "1.234 12.34 123.4"),
        ("rv_2", "real", "4.321 43.21"),
        ("uiv_1", "uint", "1234 567 89"),
        ("iv_1", "int", "-1234 4321"),
        ("iv_2", "int", "-567 89"),
        ("iv_3", "int", "98 76 54"),
        ("dv_1", "dof_id_type", "12 123"),
        ("dv_2", "dof_id_type", "45 678 9"),
        ("sv_1", "subdomain_id_type", "21 321"),
        ("sv_2", "subdomain_id_type", "9 876 54"),
        ("pv_1", "point", "2.0 -1.0 3.0 2.0 2.0 -1.0"),
        ("pv_2", "point", "5.0 -2.0 3.0 1.0 -3.0 -2.0 4.0 -1.0 -2.5"),
    ];
    for (name, kind, value) in ALL {
        let wrong = match m.data.get(name) {
            None => " is missing".to_string(),
            Some((k, _)) if k != kind => format!(" of type {kind} is missing"),
            Some((_, v)) if v != value => " has an incorrect value.".to_string(),
            _ => continue,
        };
        return Err(Error::input(format!("Mesh metadata {name}{wrong}")));
    }
    Ok(())
}
