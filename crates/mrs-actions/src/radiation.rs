// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[GrayDiffuseRadiation]`, ported from `RadiationTransferAction`: each block divides its
//! boundaries into patches, and becomes the user objects and conditions of their exchange.

use crate::Reader;
use crate::batch::field;
use crate::contact::section;
use mrs_core::{Error, Loc, Result};
use mrs_hit::Node;
use mrs_mesh::{self as modify, Mesh, Point};
use mrs_params::{InputParameters, Ty};

const NAME: &str = "GrayDiffuseRadiation";
const PARTITIONERS: &str = "default metis parmetis linear centroid hilbert_sfc morton_sfc grid";

fn declared() -> InputParameters {
    let faces = "CONSTANT FIRST SECOND THIRD FOURTH FIFTH SIXTH SEVENTH EIGHTH NINTH TENTH ELEVENTH TWELFTH THIRTEENTH FOURTEENTH FIFTEENTH SIXTEENTH SEVENTEENTH EIGHTTEENTH NINTEENTH TWENTIETH";
    InputParameters::new()
        .req("boundary", Ty::Strs, "The boundaries that participate in the radiative exchange.")
        .def("adiabatic_boundary", Ty::Strs, "", "The adiabatic boundaries that participate in the radiative exchange.")
        .def("fixed_temperature_boundary", Ty::Strs, "", "The fixed temperature boundaries that participate in the radiative exchange.")
        .def("fixed_boundary_temperatures", Ty::Strs, "", "The temperatures of the fixed boundary.")
        .req("n_patches", Ty::Ints, "Number of radiation patches per sideset.")
        .def("partitioners", Ty::Multi(PARTITIONERS), "default", "Specifies a mesh partitioner to use when preparing the radiation patches.")
        .opt("centroid_partitioner_directions", Ty::Multi("x y z radial"), "Specifies the sort direction if using the centroid partitioner. Available options: x, y, z, radial")
        .req("temperature", Ty::Str, "The coupled temperature variable.")
        .req("emissivity", Ty::Strs, "Emissivities for each boundary.")
        .def("view_factor_calculator", Ty::Enum("analytical ray_tracing"), "ray_tracing", "The view factor calculator being used.")
        .def("print_view_factor_info", Ty::Bool, false, "Flag to print information about computed view factors.")
        .def("normalize_view_factor", Ty::Bool, true, "Determines if view factors are normalized to sum to one (consistent with their definition).")
        .def("symmetry_boundary", Ty::Strs, "", "The sidesets that represent symmetry lines/planes for the problem. These sidesets do not participate in the radiative exchangeso they should not be listed in the sidesets parameter.")
        .def("ray_tracing_face_type", Ty::Enum("GAUSS GRID"), "GRID", "The face quadrature rule type used for ray tracing.")
        .def("ray_tracing_face_order", Ty::Enum(faces), "CONSTANT", "The face quadrature rule order used for ray tracing.")
        .def("polar_quad_order", Ty::Uint, 16, "Order of the polar quadrature [polar angle is between ray and normal]. Must be even. Only used if view_factor_calculator = ray_tracing.")
        .def("azimuthal_quad_order", Ty::Uint, 8, "Order of the azimuthal quadrature per quadrant [azimuthal angle is measured in a plane perpendicular to the normal]. Only used if view_factor_calculator = ray_tracing.")
        .def("add_heat_flux_aux", Ty::Bool, false, "If true, add a heat flux aux variable")
        .opt("heat_flux_variable", Ty::Str, "Heat flux aux variable name; this must be provided if 'add_heat_flux_aux' is true")
        .opt("heat_flux_aux_block", Ty::Strs, "Subdomains to use for heat flux aux if 'add_heat_flux_aux' is true")
}

/// The checked parameters of every block.
pub(crate) fn read(r: &Reader) -> Result<Vec<InputParameters>> {
    let mut all = Vec::new();
    for block in r.root.sections().filter(|s| s.name() == NAME) {
        for b in r.active(block)? {
            let mut p = declared();
            p.class = "RadiationTransferAction".into();
            r.read(&mut p, b, &format!("{NAME}/{}", b.name()))?;
            check(r, &p)?;
            all.push(p);
        }
    }
    Ok(all)
}

fn check(r: &Reader, p: &InputParameters) -> Result<()> {
    let names = p.strs("boundary");
    let symmetry = p.strs("symmetry_boundary");
    if p.option("view_factor_calculator")? == "RAY_TRACING" {
        if let Some(n) = names.iter().find(|n| symmetry.contains(n)) {
            let text = format_args!(
                "Boundary {n} is present in parameter boundary and symmetry_boundary."
            );
            return Err(p.err("boundary", text));
        }
    } else {
        for n in [
            "polar_quad_order",
            "azimuthal_quad_order",
            "ray_tracing_face_type",
            "ray_tracing_face_order",
        ] {
            if p.is_set(n) {
                r.warnings.borrow_mut().push(format!("{}/{n}: Only used for view_factor_calculator = ray_tracing. It is ignored for this calculation.", p.path));
            }
        }
        if !symmetry.is_empty() {
            return Err(p.err(
                "symmetry_boundary",
                "Symmetry boundaries are only supported with view_factor_calculator = ray_tracing.",
            ));
        }
    }
    for n in ["heat_flux_variable", "heat_flux_aux_block"] {
        if p.bool("add_heat_flux_aux")? && !p.is_set(n) {
            let text = "If 'add_heat_flux_aux' is true, then this parameter must be provided.";
            return Err(p.err(n, text));
        }
    }
    if p.strs("fixed_temperature_boundary").len() != p.strs("fixed_boundary_temperatures").len() {
        return Err(p.err("fixed_boundary_temperatures", "The number of entries must match the number of entries in 'fixed_temperature_boundary'."));
    }
    for n in ["adiabatic_boundary", "fixed_temperature_boundary"] {
        if p.strs(n).iter().any(|b| !names.contains(b)) {
            let text = format_args!("The boundaries in '{n}' must be a subset of 'boundary'.");
            return Err(p.err(n, text));
        }
    }
    Ok(())
}

/// Adds the generators that divide the boundaries behind the last one of the mesh.
pub(crate) fn patches(r: &Reader, actions: &[InputParameters]) -> Result<Node> {
    let mut root = r.root.clone();
    for p in actions {
        let names = p.strs("boundary");
        let counts = p.ints("n_patches")?;
        let mut kinds = p.strs("partitioners");
        if !p.is_set("partitioners") {
            kinds = vec!["metis".into(); names.len()];
        }
        let directions = p.strs("centroid_partitioner_directions");
        if names.len() != counts.len() {
            return Err(
                p.obj_err("n_patches parameter must have same length as boundary parameter.")
            );
        }
        if names.len() != kinds.len() {
            return Err(
                p.obj_err("partitioners parameter must have same length as boundary parameter.")
            );
        }
        let centroid = |k: &String| k.eq_ignore_ascii_case("centroid");
        if kinds.iter().any(centroid) && directions.len() != names.len() {
            return Err(p.obj_err("centroid partitioner is selected for at least one sideset. centroid_partitioner_directions parameter must have same length as boundary parameter."));
        }
        let mesh = root
            .children
            .iter_mut()
            .find(|c| !c.is_field() && c.name() == "Mesh");
        let Some(mesh) = mesh.filter(|m| m.sections().next().is_some()) else {
            return Err(p.obj_err("This action adds MeshGenerator objects and therefore only works with a MeshGeneratorMesh."));
        };
        let Some(mut last) = last(mesh) else {
            // the mesh reports what is wrong with its generators
            return Ok(root);
        };
        for (j, name) in names.iter().enumerate() {
            let mut fields = vec![
                ("type", "PatchSidesetGenerator".to_string()),
                ("input", last),
                ("boundary", name.clone()),
                ("n_patches", counts[j].to_string()),
                ("partitioner", kinds[j].clone()),
            ];
            if centroid(&kinds[j]) {
                fields.push(("centroid_partitioner_direction", directions[j].clone()));
            }
            last = format!("patch_side_set_generator_{name}");
            mesh.children.push(made(&last, &p.loc, fields));
        }
        if mesh.str("final_generator").is_some() {
            mesh.children
                .retain(|c| !(c.is_field() && c.name() == "final_generator"));
            let end = field("final_generator", &last, &p.loc);
            mesh.children.insert(0, end);
        }
    }
    Ok(root)
}

/// Name of the generator that gives the mesh, if there is one.
fn last(mesh: &Node) -> Option<String> {
    if let Some(n) = mesh.str("final_generator") {
        return Some(n);
    }
    let words = |b: &Node, n: &str| mrs_params::words(&b.str(n).unwrap_or_default());
    let used: Vec<String> = (mesh.sections())
        .flat_map(|b| ["input", "inputs"].map(|n| words(b, n)))
        .flatten()
        .collect();
    let mut ends = mesh
        .sections()
        .filter(|b| !used.iter().any(|u| u == b.name()));
    match (ends.next(), ends.next()) {
        (Some(b), None) => Some(b.name().to_string()),
        _ => None,
    }
}

fn made(name: &str, loc: &Loc, fields: Vec<(&str, String)>) -> Node {
    let of = |(n, v): &(&str, String)| field(n, v, loc);
    section(name, loc, fields.iter().map(of).collect())
}

/// Adds the objects of the exchange; the mesh has the patches.
pub(crate) fn objects(root: &Node, mesh: &Mesh, actions: &[InputParameters]) -> Result<Node> {
    let mut root = root.clone();
    root.children.retain(|c| c.is_field() || c.name() != NAME);
    for p in actions {
        const HOW: &str = "view_factor_calculator";
        if p.option(HOW)? == "RAY_TRACING" {
            let text = format!("'{}/{HOW} = ray_tracing' is not ported yet", p.path);
            return Err(Error::not_ported(text).at(p.loc_of(HOW)));
        }
        let names = p.strs("boundary");
        let of = |name: &String| -> Vec<String> {
            let id = mesh.boundary_id(name).unwrap_or(-1);
            let base = match mesh.boundary_names.get(&id) {
                Some(n) if !n.is_empty() => n.clone(),
                _ => id.to_string(),
            };
            (0..)
                .map(|i| format!("{base}_{i}"))
                .take_while(|n| mesh.boundary_names.values().any(|b| b == n))
                .collect()
        };
        let all: Vec<Vec<String>> = names.iter().map(of).collect();
        let patches = |on: &[String]| -> Vec<String> {
            let sets = on.iter().filter_map(|n| names.iter().position(|m| m == n));
            sets.flat_map(|i| all[i].clone()).collect()
        };
        let each = |of: &[String], on: &[String]| -> Vec<String> {
            let repeat = |(v, n): (&String, &String)| {
                vec![v.clone(); patches(std::slice::from_ref(n)).len()]
            };
            of.iter().zip(on).flat_map(repeat).collect()
        };
        let emissivity = p.strs("emissivity");
        if emissivity.len() != names.len() {
            return Err(p.obj_err(
                "emissivity parameter needs to be the same size as the boundary parameter.",
            ));
        }
        let (adiabatic, fixed) = (
            p.strs("adiabatic_boundary"),
            p.strs("fixed_temperature_boundary"),
        );
        let to = p.strs("fixed_boundary_temperatures");
        let (name, temperature) = (&p.name, p.str("temperature")?);
        let factors = format!("view_factor_uo_{name}");
        let exchange = format!("view_factor_surface_radiation_{name}");
        let boundary = patches(&names).join(" ");
        let mut add = |system: &str, name: &str, fields: Vec<(&str, String)>| {
            let object = made(name, &p.loc, fields);
            root.children.push(section(system, &p.loc, vec![object]));
        };
        add(
            "UserObjects",
            &exchange,
            vec![
                ("type", "ViewFactorObjectSurfaceRadiation".into()),
                ("temperature", temperature.clone()),
                ("emissivity", each(&emissivity, &names).join(" ")),
                ("boundary", boundary.clone()),
                ("adiabatic_boundary", patches(&adiabatic).join(" ")),
                ("fixed_temperature_boundary", patches(&fixed).join(" ")),
                ("fixed_boundary_temperatures", each(&to, &fixed).join(" ")),
                ("view_factor_object_name", factors.clone()),
                ("execute_on", "LINEAR TIMESTEP_END".into()),
            ],
        );
        add(
            "UserObjects",
            &factors,
            vec![
                ("type", "UnobstructedPlanarViewFactor".into()),
                ("boundary", boundary.clone()),
                ("execute_on", "INITIAL".into()),
            ],
        );
        let free = |n: &&String| !adiabatic.contains(n) && !fixed.contains(n);
        let free: Vec<String> = names.iter().filter(free).cloned().collect();
        if !free.is_empty() {
            add(
                "BCs",
                &format!("gray_lamber_neumann_bc_{name}"),
                vec![
                    ("type", "GrayLambertNeumannBC".into()),
                    ("variable", temperature.clone()),
                    ("boundary", patches(&free).join(" ")),
                    ("surface_radiation_object_name", exchange.clone()),
                ],
            );
        }
        for (on, f) in fixed.iter().zip(&to) {
            add(
                "BCs",
                &format!("fixed_temperature_bc_{name}_{on}"),
                vec![
                    ("type", "FunctionDirichletBC".into()),
                    ("variable", temperature.clone()),
                    ("function", f.clone()),
                    ("boundary", on.clone()),
                ],
            );
        }
        if p.bool("add_heat_flux_aux")? {
            let variable = p.str("heat_flux_variable")?;
            add(
                "AuxVariables",
                &variable,
                vec![
                    ("order", "CONSTANT".into()),
                    ("family", "MONOMIAL".into()),
                    ("block", p.str("heat_flux_aux_block")?),
                ],
            );
            add(
                "AuxKernels",
                "radiation_heat_flux_aux_kernel",
                vec![
                    ("type", "GrayLambertRadiationHeatFluxAux".into()),
                    ("variable", variable.clone()),
                    ("boundary", boundary.clone()),
                    ("surface_radiation_object", exchange.clone()),
                    ("execute_on", "INITIAL TIMESTEP_END".into()),
                ],
            );
        }
    }
    Ok(root)
}

pub(crate) const PATCHES: &str = "PatchSidesetGenerator";
pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    (class == PATCHES).then(|| {
        crate::mesh::input()
            .req("boundary", Ty::Str, "The boundary that will be divided into patches")
            .req("n_patches", Ty::Uint, "Number of patches")
            .range("n_patches", "n_patches>0")
            .def("partitioner", Ty::Enum(PARTITIONERS), "default", "Specifies a mesh partitioner to use when splitting the mesh for a parallel computation.")
            .opt("centroid_partitioner_direction", Ty::Enum("x y z radial"), "Specifies the sort direction if using the centroid partitioner. Available options: x, y, z, radial")
    })
}

/// `PatchSidesetGenerator`: divides a boundary into patches, each a boundary of its own.
pub(crate) fn divide(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let name = p.str("boundary")?;
    let id = m.boundary_id(&name).ok_or_else(|| {
        let text =
            format_args!("The provided boundary name or ID ({name}) does not exist in the mesh.");
        p.err("boundary", text)
    })?;
    let sides = m.side_sets.get(&id).cloned().unwrap_or_default();
    let at: Vec<Point> = (sides.iter())
        .map(|&(e, s)| m.side_centroid(e as usize, s.into()))
        .collect();
    let mut n = p.uint("n_patches")?;
    let kind = p.option("partitioner")?;
    let size = sides.len() / n;
    if size == 0 && kind != "GRID" {
        let text = format_args!("the boundary has {} sides, fewer than patches", sides.len());
        return Err(p.err("n_patches", text));
    }
    let part: Vec<usize> = match kind.as_str() {
        "GRID" => {
            let nodes: Vec<Point> = (sides.iter())
                .flat_map(|&(e, s)| m.side_nodes(e as usize, s.into()))
                .map(|i| m.nodes[i as usize])
                .collect();
            let (part, count) = grid(&nodes, &at, n, m.dim);
            if count != n {
                println!(
                    "Note: For creating radiation patches for boundary {id} using grid partitioner number of patches was changed from {n} to {count}"
                );
            }
            n = count;
            part
        }
        // one part, whatever the method
        _ if n == 1 => vec![0; sides.len()],
        "LINEAR" => {
            let of = |i| Some(i / size).filter(|&k| k < n).unwrap_or(0);
            (0..sides.len()).map(of).collect()
        }
        "CENTROID" => {
            const BY: &str = "centroid_partitioner_direction";
            if !p.is_set(BY) {
                return Err(p.err(BY, "If using the centroid partitioner you _must_ specify centroid_partitioner_direction!"));
            }
            let by = p.option(BY)?;
            let key = |x: &Point| match by.as_str() {
                "X" => x[0],
                "Y" => x[1],
                "Z" => x[2],
                _ => x.iter().map(|v| v * v).sum::<f64>().sqrt(),
            };
            let mut order: Vec<usize> = (0..sides.len()).collect();
            order.sort_by(|&a, &b| key(&at[a]).total_cmp(&key(&at[b])));
            let mut part = vec![0; sides.len()];
            for (i, &s) in order.iter().enumerate() {
                part[s] = (i / size).min(n - 1);
            }
            part
        }
        _ => {
            let text = format!(
                "the partitioner '{}' of '{}' is not ported yet",
                kind.to_lowercase(),
                p.path
            );
            return Err(Error::not_ported(text).at(p.loc_of("partitioner")));
        }
    };
    let mut used = part.clone();
    used.sort_unstable();
    used.dedup();
    if used.len() != n {
        println!(
            "Some partitions for side set {id} are empty. Adjusting number of patches from {n} to {}",
            used.len()
        );
    }
    let base = m.boundary_names.get(&id).cloned().unwrap_or_default();
    for (k, &u) in used.iter().enumerate() {
        let name = format!("{base}_{k}");
        let mine = sides.iter().zip(&part).filter(|(_, p)| **p == u);
        let mine = mine.map(|(s, _)| *s).collect();
        let id = crate::mesh::boundary_id(m, &name);
        modify::add_sides(m, mine, id, &name);
    }
    Ok(())
}

/// Part of each side in a regular grid over the box of the boundary, and the number of parts.
fn grid(nodes: &[Point], at: &[Point], n: usize, dim: usize) -> (Vec<usize>, usize) {
    let end = |k: usize, f: fn(f64, f64) -> f64, from| nodes.iter().map(|x| x[k]).fold(from, f);
    let lo: Point = std::array::from_fn(|k| end(k, f64::min, f64::MAX));
    let size: Point = std::array::from_fn(|k| end(k, f64::max, f64::MIN) - lo[k]);
    let mut cells = [1; 3];
    if dim == 2 {
        let widest = (1..3).fold(0, |a, b| if size[a] < size[b] { b } else { a });
        cells[widest] = n;
    } else {
        let flat = (1..3).fold(0, |a, b| if size[a] > size[b] { b } else { a });
        let [a, b] = [[1, 2], [0, 2], [1, 0]][flat];
        let along = |x: f64, y: f64| (x / y * n as f64).sqrt().round() as usize;
        cells[a] = along(size[a], size[b]);
        cells[b] = along(size[b], size[a]);
    }
    let part = |x: &Point| {
        let i: [usize; 3] = std::array::from_fn(|k| {
            let d = x[k] - lo[k];
            let first = d.abs() < 1e-12;
            if first {
                0
            } else {
                (d / (size[k] / cells[k] as f64)).floor() as usize
            }
        });
        i[0] + cells[0] * (i[1] + i[2] * cells[1])
    };
    (at.iter().map(part).collect(), cells.iter().product())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_covers_a_square() {
        let nodes = [[0.0; 3], [2.0, 1.0, 0.0]];
        let at = [
            [0.5, 0.25, 0.0],
            [1.5, 0.25, 0.0],
            [0.5, 0.75, 0.0],
            [1.5, 0.75, 0.0],
        ];
        // 8 patches: 4 along x, 2 along y
        assert_eq!(grid(&nodes, &at, 8, 3), (vec![1, 3, 5, 7], 8));
        assert_eq!(grid(&nodes, &at, 2, 2), (vec![0, 1, 0, 1], 2));
    }
}
