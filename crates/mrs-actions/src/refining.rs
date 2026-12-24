// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh generators that refine a part of a mesh.

use crate::Reader;
use crate::generators::source;
use mrs_core::{Error, Result};
use mrs_mesh::{Forest, Mark, Mesh};
use mrs_params::{InputParameters, Ty};

const BLOCK: &str = "RefineBlockGenerator";
const SIDES: &str = "RefineSidesetGenerator";
const FLAT: &str = "FlattenRefinementGenerator";
pub(crate) const CLASSES: [&str; 3] = [BLOCK, SIDES, FLAT];

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let graded = |p: InputParameters| {
        p.def("enable_neighbor_refinement", Ty::Bool, true, "Toggles whether neighboring level one elements should be refined or not. Defaults to true. False may lead to unsupported mesh non-conformality without great care.")
    };
    Some(match class {
        BLOCK => graded(source())
            .req("input", Ty::Str, "Input mesh to refine")
            .req("block", Ty::Strs, "The list of blocks to be refined")
            .req("refinement", Ty::Ints, "Minimum amount of times to refine each block, corresponding to their index in 'block'. A single value can be specified to refine all blocks.")
            .def("max_element_volume", Ty::Real, 1e8, "If elements are above that size, they will be refined more"),
        SIDES => graded(source())
            .req("input", Ty::Str, "Input mesh to modify")
            .req("boundaries", Ty::Strs, "The list of boundaries to be modified")
            .req("refinement", Ty::Ints, "The amount of times to refine each sideset, corresponding to their index in 'boundaries'")
            .def("boundary_side", Ty::Multi("primary secondary both"), "both", "Whether the generator should refine itself(primary), its neighbors(secondary), or itself and its neighbors(both)"),
        FLAT => source()
            .req("input", Ty::Str, "The mesh whose refinement will be flattened")
            .only(&[("first_order", "false")]),
        _ => return None,
    })
}

/// Generators that keep the elements and nodes of a refined mesh as they are.
const HARMLESS: [&str; 13] = [
    "RenameBlockGenerator",
    "RenameBoundaryGenerator",
    "ParsedGenerateSideset",
    "SideSetsAroundSubdomainGenerator",
    "SideSetsBetweenSubdomainsGenerator",
    "SideSetsFromNormalsGenerator",
    "SideSetsFromPointsGenerator",
    "SideSetsFromBoundingBoxGenerator",
    "BoundingBoxNodeSetGenerator",
    "ExtraNodesetGenerator",
    "MeshDiagnosticsGenerator",
    "BreakBoundaryOnSubdomainGenerator",
    "BoundaryDeletionGenerator",
];

/// Refuses generators that would lose track of the sides where levels meet.
pub(crate) fn check(p: &InputParameters, inputs: &[Mesh]) -> Result<()> {
    let class = p.class.as_str();
    if class == "StitchedMeshGenerator" && inputs.iter().any(|m| m.levels.iter().any(|&l| l > 0)) {
        // upstream, a side of a refined element that meets a coarse one still knows its parent
        let text = format!("'{class}' of a mesh that was refined locally is not ported yet");
        return Err(Error::not_ported(text).at(&p.loc));
    }
    let fits = CLASSES.contains(&class) || HARMLESS.contains(&class);
    if fits || inputs.iter().all(|m| m.hanging.is_empty()) {
        return Ok(());
    }
    let text = format!("'{class}' on a mesh with hanging nodes is not ported yet");
    Err(Error::not_ported(text).at(&p.loc))
}

/// All levels of a mesh: those that the generators made, if there are any.
pub(crate) fn levels_of(r: &Reader, m: &Mesh) -> Result<Forest> {
    if m.levels.iter().all(|&l| l == 0) {
        return Forest::new(m);
    }
    let known = r.forest.take().filter(|f| f.describes(m));
    known.ok_or_else(|| {
        Error::not_ported(
            "refining a mesh that was changed after a partial refinement is not ported yet",
        )
    })
}

struct Growing {
    mesh: Mesh,
    forest: Forest,
}
impl Growing {
    fn split(&mut self, chosen: &[bool]) -> Result<bool> {
        let marks: Vec<Mark> = (chosen.iter())
            .map(|&c| if c { Mark::Refine } else { Mark::Keep })
            .collect();
        let shape = |t, i, x| mrs_fe::geometric(t, i, x).0;
        let new = self.forest.adapt(&marks, &shape)?;
        let changed = new.is_some();
        if let Some(c) = new {
            self.mesh = c.mesh;
        }
        Ok(changed)
    }
}

pub(crate) fn run(r: &Reader, p: &InputParameters, mut m: Mesh) -> Result<Mesh> {
    if p.class == FLAT {
        m.levels.clear();
        m.hanging.clear();
        return Ok(m);
    }
    let mut times: Vec<usize> = Vec::new();
    for t in p.ints("refinement")? {
        times.push(usize::try_from(t).unwrap_or(0));
    }
    let names = p.strs(if p.class == BLOCK {
        "block"
    } else {
        "boundaries"
    });
    if p.class == BLOCK && times.len() == 1 {
        times.resize(names.len(), times[0]);
    }
    if times.len() != names.len() {
        let what = if p.class == BLOCK {
            "blocks"
        } else {
            "boundaries"
        };
        let text = format!("The {what} and refinement parameter vectors should be the same size");
        return Err(p.err("refinement", text));
    }
    let mut g = Growing {
        forest: levels_of(r, &m)?,
        mesh: m,
    };
    g.forest.graded = p.bool("enable_neighbor_refinement")?;
    match p.class.as_str() {
        BLOCK => blocks(p, &names, &times, &mut g)?,
        _ => sides(p, &names, &times, &mut g)?,
    }
    g.forest.graded = true;
    *r.forest.borrow_mut() = Some(g.forest);
    Ok(g.mesh)
}

/// `RefineBlockGenerator::generate`
fn blocks(p: &InputParameters, names: &[String], times: &[usize], g: &mut Growing) -> Result<()> {
    let mut ids = Vec::new();
    for n in names {
        let known = g.mesh.block_id(n).filter(|b| g.mesh.blocks().contains(b));
        ids.push(known.ok_or_else(|| {
            let id = n.parse().unwrap_or(-1);
            let all: Vec<String> = g.mesh.blocks().iter().map(ToString::to_string).collect();
            p.err("block", format_args!("The block '{n}' was not found within the mesh.\nBlock ID: {id}\nBlock IDs in the mesh: {}", all.join(", ")))
        })?);
    }
    for step in 0..times.iter().copied().max().unwrap_or(0) {
        let on = |b: &i32| ids.iter().zip(times).any(|(i, &t)| i == b && t > step);
        let chosen: Vec<bool> = g.mesh.subdomain.iter().map(on).collect();
        g.split(&chosen)?;
    }
    let most = p.real("max_element_volume")?;
    loop {
        let large = |e| ids.contains(&g.mesh.subdomain[e]) && mrs_fe::volume(&g.mesh, e) >= most;
        let chosen: Vec<bool> = (0..g.mesh.n_elems()).map(large).collect();
        if !chosen.contains(&true) || !g.split(&chosen)? {
            return Ok(());
        }
    }
}

/// `RefineSidesetGenerator::generate`
fn sides(p: &InputParameters, names: &[String], times: &[usize], g: &mut Growing) -> Result<()> {
    let which = p.strs("boundary_side");
    if which.len() != names.len() {
        let text = "The boundaries and boundary_side parameter vectors should be the same size";
        return Err(p.err("boundary_side", text));
    }
    let mut ids = Vec::new();
    for n in names {
        ids.push(g.mesh.boundary_id(n).ok_or_else(|| {
            let text = format_args!("The boundary '{n}' was not found within the mesh");
            p.err("boundaries", text)
        })?);
    }
    for step in 0..times.iter().copied().max().unwrap_or(0) {
        let mut chosen = vec![false; g.mesh.n_elems()];
        for ((id, &t), side) in ids.iter().zip(times).zip(&which) {
            if t <= step {
                continue;
            }
            let side = side.to_lowercase();
            let set = g.mesh.side_sets.get(id).map_or(&[][..], |s| &s[..]);
            let own: std::collections::HashSet<(u32, u32)> =
                set.iter().map(|s| (s.0, u32::from(s.1))).collect();
            if side != "secondary" {
                own.iter().for_each(|s| chosen[s.0 as usize] = true);
            }
            if side != "primary" {
                for [a, s, b, r] in g.mesh.internal_sides() {
                    for (at, other) in [((a, s), b), ((b, r), a)] {
                        chosen[other as usize] |= own.contains(&at);
                    }
                }
            }
        }
        g.split(&chosen)?;
    }
    Ok(())
}
