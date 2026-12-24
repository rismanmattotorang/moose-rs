// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh generators that number elements ("extra element integers" in MOOSE).

use crate::generators::{parsed, parsing};
use crate::{Item, Reader, run, warn};
use mrs_core::{Error, Result};
use mrs_dof::VarSpec;
use mrs_fe::FeType;
use mrs_io::{Exodus, Writer};
use mrs_mesh::{Mesh, NO_ID, Point, combinations};
use mrs_params::{InputParameters, Ty};

pub(crate) const CLASSES: [&str; 3] = [
    "ParsedExtraElementIDGenerator",
    "UniqueExtraIDMeshGenerator",
    "PlaneIDMeshGenerator",
];

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let input = || InputParameters::new().req("input", Ty::Str, "The mesh we want to modify");
    let on = "Only set ids for elements within these restricted subdomains (empty means the entire domain)";
    Some(match class {
        "ParsedExtraElementIDGenerator" => with_ids(parsing(input()))
            .req("expression", Ty::Str, "Function expression to return the extra element ID based on element centroid")
            .req("extra_elem_integer_name", Ty::Str, "Name of the extra element integer to be added by this generator")
            .opt("restricted_subdomains", Ty::Strs, on),
        "UniqueExtraIDMeshGenerator" => input()
            .req("id_name", Ty::Strs, "Existing extra integer ID names that is used to generate a new extra integer ID by finding unique combinations of their values")
            .req("new_id_name", Ty::Str, "New extra integer ID name")
            .opt("new_id_rule", Ty::Ints, "Vector of unsigned integers to determine new integer ID values by multiplying the provided integers to the corresponding existing ID values and then summing the resulting values")
            .opt("restricted_subdomains", Ty::Strs, on),
        "PlaneIDMeshGenerator" => input()
            .req("plane_coordinates", Ty::Reals, "Coordinates of planes along the axis. The origin are at x/y/z=0 depending on the axis")
            .opt("num_ids_per_plane", Ty::Ints, "Number of unique ids per plane")
            .def("plane_axis", Ty::Enum("x y z"), "z", "Axis of plane")
            .req("id_name", Ty::Str, "Name of extra integer ID set")
            .def("tolerance", Ty::Real, 1e-4, "Tolerance for plane coordinate check"),
        _ => return None,
    })
}

/// The parameter for numbers of the elements that an expression uses.
pub(crate) fn with_ids(p: InputParameters) -> InputParameters {
    p.opt(
        "extra_element_id_names",
        Ty::Strs,
        "Extra element integers used in the parsed expression",
    )
}

/// The value of an expression of the centroid of an element and of its numbers.
pub(crate) fn by_element(
    p: &InputParameters,
    m: &Mesh,
    param: &str,
    centre: fn(&Mesh, usize) -> Point,
) -> Result<impl Fn(&Mesh, usize) -> f64 + use<>> {
    let names = p.strs("extra_element_id_names");
    let ids = names
        .iter()
        .map(|n| existing(p, m, "extra_element_id_names", n));
    let ids: Vec<usize> = ids.collect::<Result<_>>()?;
    let mut vars = vec!["x", "y", "z"];
    vars.extend(names.iter().map(String::as_str));
    vars.push("invalid_elem_id");
    let f = parsed(p, param, &vars)?;
    Ok(move |m: &Mesh, e: usize| {
        let mut x = centre(m, e).to_vec();
        x.extend(ids.iter().map(|&k| m.integers[k].1[e] as f64));
        x.push(NO_ID as f64);
        f(&x)
    })
}

/// Place of the numbers of a name.
pub(crate) fn existing(p: &InputParameters, m: &Mesh, param: &str, name: &str) -> Result<usize> {
    m.integer(name).ok_or_else(|| {
        p.err(
            param,
            format_args!("Mesh does not have an element integer names as {name}"),
        )
    })
}

/// Tells for each element whether the parameter `restricted_subdomains` admits it.
pub(crate) fn admitted(p: &InputParameters, m: &Mesh) -> Result<Vec<bool>> {
    let param = "restricted_subdomains";
    if !p.is_set(param) {
        return Ok(vec![true; m.n_elems()]);
    }
    let known = m.blocks();
    let mut ids = Vec::new();
    for n in p.strs(param) {
        let id = m.block_id(&n).filter(|b| known.contains(b));
        ids.push(id.ok_or_else(|| {
            p.err(
                param,
                format_args!("The block '{n}' was not found in the mesh"),
            )
        })?);
    }
    Ok(m.subdomain.iter().map(|b| ids.contains(b)).collect())
}

/// Adds a list of numbers; that it is there already is worth a warning.
fn add(p: &InputParameters, m: &mut Mesh, param: &str) -> Result<usize> {
    let name = p.str(param)?;
    if m.integer(&name).is_some() {
        println!(
            "*** Warning ***\n{}/{param}: An element integer with the name '{name}' already exists",
            p.path
        );
    }
    Ok(m.add_integer(&name))
}

pub(crate) fn run(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    match p.class.as_str() {
        "ParsedExtraElementIDGenerator" => {
            let value = by_element(p, m, "expression", crate::splitting::true_centroid)?;
            let part = admitted(p, m)?;
            let k = m.add_integer(&p.str("extra_elem_integer_name")?);
            for e in (0..m.n_elems()).filter(|&e| part[e]) {
                let v = value(m, e);
                if v < 0.0 || v.is_nan() {
                    // upstream converts it, with a result that C++ does not define
                    return Err(p.err(
                        "expression",
                        format_args!("the value {v} at element {e} is not a number of an element"),
                    ));
                }
                m.integers[k].1[e] = if v == NO_ID as f64 { NO_ID } else { v as u64 };
            }
        }
        "UniqueExtraIDMeshGenerator" => {
            let names = p.strs("id_name");
            let rule = p.ints("new_id_rule")?;
            if p.is_set("new_id_rule") && rule.len() != names.len() {
                let text =
                    "This parameter, if provided, must have a length equal to length of id_name.";
                return Err(p.err("new_id_rule", text));
            }
            if rule.iter().any(|r| *r < 0) {
                return Err(p.err("new_id_rule", "must not be negative"));
            }
            let part = admitted(p, m)?;
            let from = names.iter().map(|n| existing(p, m, "id_name", n));
            let from: Vec<usize> = from.collect::<Result<_>>()?;
            let columns: Vec<&[u64]> = from.iter().map(|&k| &m.integers[k].1[..]).collect();
            let mut ids: Vec<Option<u64>> = (combinations(&columns, &part).0.into_iter())
                .map(|i| i.map(|i| i as u64))
                .collect();
            if p.is_set("new_id_rule") {
                for (e, id) in ids.iter_mut().enumerate().filter(|(_, id)| id.is_some()) {
                    let terms = rule.iter().zip(&columns);
                    *id = Some(terms.fold(0, |sum: u64, (r, c)| {
                        sum.wrapping_add((*r as u64).wrapping_mul(c[e]))
                    }));
                }
            }
            let k = add(p, m, "new_id_name")?;
            for (to, id) in m.integers[k].1.iter_mut().zip(ids) {
                *to = id.unwrap_or(*to);
            }
        }
        _ => planes(p, m)?,
    }
    Ok(())
}

/// `PlaneIDMeshGenerator`.
fn planes(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let param = "plane_coordinates";
    let base = p.reals(param)?;
    let mut planes = base.clone();
    if p.is_set("num_ids_per_plane") {
        let layers = p.ints("num_ids_per_plane")?;
        if base.len() != layers.len() + 1 {
            let text = "Sizes of 'plane_coordinates' and 'num_ids_per_plane' disagree";
            return Err(p.err(param, text));
        }
        planes.truncate(1);
        for (w, &n) in base.windows(2).zip(&layers) {
            if w[0] >= w[1] - 1e-12 {
                return Err(p.err(param, "Plane coordinates must be in increasing order"));
            }
            for _ in 0..n {
                planes.push(planes[planes.len() - 1] + (w[1] - w[0]) / n as f64);
            }
        }
    }
    if planes.len() < 2 {
        return Err(p.err(param, "Size of 'plane_coordinates' should be at least two"));
    }
    let axis = match &*p.option("plane_axis")? {
        "X" => 0,
        "Y" => 1,
        _ => 2,
    };
    if m.dim < axis + 1 {
        let text = "Plane axis must be contained in the mesh. Check mesh dimension";
        return Err(p.err("plane_axis", text));
    }
    let layer = |x: f64| -> Result<u64> {
        if !(x >= planes[0] && x <= planes[planes.len() - 1]) {
            return Err(p.obj_err(format_args!("The planes do not cover element at {x}")));
        }
        let i = planes.windows(2).position(|w| w[0] < x && w[1] >= x);
        Ok(i.unwrap_or(0) as u64)
    };
    let tolerance = p.real("tolerance")?;
    let mut ids = Vec::new();
    for e in 0..m.n_elems() {
        let at = m.centroid(e);
        let id = layer(at[axis])?;
        for &n in m.elem(e) {
            let x = m.nodes[n as usize][axis];
            if layer(x - (x - at[axis]) * tolerance)? != id {
                return Err(p.obj_err(format_args!(
                    "Element at (x,y,z)=({:8}, {:8}, {:8}) is cut by the planes",
                    at[0], at[1], at[2]
                )));
            }
        }
        ids.push(id);
    }
    let k = add(p, m, "id_name")?;
    m.integers[k].1 = ids;
    Ok(())
}

/// Adds an auxiliary variable for each of the numbers that an output asks for
/// (`ElementIDOutputAction`).
pub(crate) fn show(
    r: &Reader,
    m: &Mesh,
    solution: &[VarSpec],
    aux: &mut Vec<VarSpec>,
    kernels: &mut Vec<Item>,
) -> Result<()> {
    let wanted = run::element_ids(r)?;
    for (name, _) in &m.integers {
        let shown = |(on, names): &(bool, Option<Vec<String>>)| {
            *on && names.as_ref().is_none_or(|n| n.contains(name))
        };
        if !wanted.iter().any(shown) {
            continue;
        }
        if solution.iter().chain(&*aux).any(|v| v.name == *name) {
            let text = format!(
                "the element integer '{name}' cannot be written, since there is a variable of this name"
            );
            return Err(Error::input(text));
        }
        let text =
            format!("[k]\nvariable = '{name}'\nextra_id_name = '{name}'\nexecute_on = INITIAL\n[]");
        let node = mrs_hit::parse("output of element integers", &text)?;
        let path = format!("AuxKernels/_output_{name}");
        let bases = [mrs_objects::Base::AuxKernel];
        let class = "ExtraElementIDAux";
        let mut item = r.item(&node.children[0], &path, class, "AuxKernels", &bases)?;
        item.p.name = format!("_output_{name}");
        kernels.push(item);
        aux.push(VarSpec {
            name: name.clone(),
            fe: FeType::P0,
            blocks: None,
            vector: false,
            dual: false,
            scaling: 1.0,
        });
    }
    Ok(())
}

/// Places of the numbers that go to the file of a mesh without a solution: all of them, unless
/// the first output that has an opinion says otherwise (`MeshOnlyAction`).
pub(crate) fn written(r: &Reader, m: &Mesh, strict: bool) -> Result<Vec<usize>> {
    let all = (0..m.integers.len()).collect();
    let names = match run::element_ids(r)?.into_iter().next() {
        None => return Ok(all),
        Some((false, _)) => return Ok(Vec::new()),
        Some((_, names)) => names,
    };
    let mut warnings = Vec::new();
    let mut found: Vec<usize> = match names {
        None => all,
        Some(names) => {
            for n in names.iter().filter(|n| m.integer(n).is_none()) {
                warnings.push(format!("Extra element id {n} defined in Outputs/extra_element_ids_to_output is not defined on the mesh and will be ignored."));
            }
            names.iter().filter_map(|n| m.integer(n)).collect()
        }
    };
    found.sort_unstable();
    found.dedup();
    if found.is_empty() {
        warnings.push("Outputs/output_extra_element_ids is set to true but no extra element ids are being outputted. Please check extra element ids are properly defined on the mesh and any variables specified in Outputs/extra_element_ids_to_output are spelled correctly.".into());
    }
    warn(&warnings, strict)?;
    Ok(found)
}

/// Writes the numbers at `places` as the only time step of a file. `order` has the elements of
/// the mesh in the order of the file.
pub(crate) fn write(
    w: &mut Writer,
    x: &Exodus,
    order: &[u32],
    m: &Mesh,
    places: &[usize],
) -> Result<()> {
    let mut values: Vec<Vec<f64>> = Vec::new();
    for &k in places {
        let mut at = 0;
        for b in &x.blocks {
            let part = &order[at..at + b.n_elems()];
            at += b.n_elems();
            // an element without a number gets -1, as upstream
            let of = |&e: &u32| match m.integers[k].1[e as usize] {
                NO_ID => -1.0,
                id => id as f64,
            };
            values.push(part.iter().map(of).collect());
        }
    }
    w.append(1.0, [].into_iter(), values.iter().map(|v| &v[..]), &[])
}
