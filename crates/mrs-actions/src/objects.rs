// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The objects of an input file, and their translation into the terms of a problem. A control
//! repeats the translation when it changes a parameter.

use super::*;
use mrs_assembly::NodeTerm;
use mrs_exec::Format;
use mrs_objects::FunctionRef;
use std::collections::BTreeSet;

/// The objects of the input by kind, those of `[Controls]` excepted. Unless something may
/// enable them later, disabled objects are left out.
pub(crate) struct Objects {
    pub functions: Vec<Item>,
    pub kernels: Vec<Item>,
    pub scalar_kernels: Vec<Item>,
    pub nodal_kernels: Vec<Item>,
    pub functor_materials: Vec<Item>,
    pub aux_scalars: Vec<Item>,
    pub bcs: Vec<Item>,
    pub dg_kernels: Vec<Item>,
    pub sources: Vec<Item>,
    pub interface_kernels: Vec<Item>,
    pub materials: Vec<Item>,
    pub interface_materials: Vec<Item>,
    pub aux_kernels: Vec<Item>,
    /// Postprocessors, then user objects and vector postprocessors.
    pub postprocessors: Vec<Item>,
    pub ics: Vec<Item>,
    pub dampers: Vec<Item>,
    pub constraints: Vec<Item>,
    pub divisions: Vec<Item>,
    pub indicators: Vec<Item>,
    pub markers: Vec<Item>,
    /// Which objects of [`Objects::lists`] run, once a control may change that.
    pub active: Option<Vec<Vec<bool>>>,
}

/// What the translation needs besides the objects.
pub(crate) struct Setting<'a> {
    pub mesh: &'a Mesh,
    pub solution: &'a [VarSpec],
    /// Names and formats of the outputs.
    pub outputs: &'a [(String, Format)],
    /// Properties that some output wants of all materials.
    pub everything: Option<&'a [String]>,
    pub print: [bool; 2],
}

/// The terms of the problem, and what the checks of the input need to know about them.
pub(crate) struct Made<'a> {
    pub physics: Physics,
    pub aux: Vec<AuxTerm>,
    pub pps: Vec<PpTerm>,
    pub pp_order: Vec<usize>,
    pub ics: Vec<IcTerm>,
    /// Without the disabled ones.
    pub dampers: Vec<DamperTerm>,
    pub ties: Vec<TieTerm>,
    pub hidden: BTreeMap<String, Vec<String>>,
    pub requests: Vec<Request>,
    pub readers: Vec<Reads>,
    pub declared: Vec<Declared>,
    pub side_users: Vec<SideUser<'a>>,
    /// Interface kernels: their boundaries and variables on both sides.
    pub facing: Vec<(&'a Item, Vec<i32>, usize, Coupled)>,
    /// Interface materials: name, properties and boundaries.
    pub interface_properties: Vec<(String, Vec<String>, Vec<i32>)>,
    pub saves: Vec<mrs_exec::Save>,
    pub indicators: Vec<mrs_exec::IndicatorTerm>,
    /// In the order in which they depend on each other.
    pub markers: Vec<mrs_exec::MarkerTerm>,
}

impl Objects {
    /// Place of the functions in [`Objects::lists`].
    pub const FUNCTIONS: usize = 0;
    const POSTPROCESSORS: usize = 11;
    const CONSTRAINTS: usize = 14;
    pub const DAMPERS: usize = 13;

    pub fn lists(&self) -> [&Vec<Item>; 17] {
        [
            &self.functions,
            &self.kernels,
            &self.scalar_kernels,
            &self.aux_scalars,
            &self.bcs,
            &self.dg_kernels,
            &self.sources,
            &self.interface_kernels,
            &self.materials,
            &self.interface_materials,
            &self.aux_kernels,
            &self.postprocessors,
            &self.ics,
            &self.dampers,
            &self.constraints,
            &self.nodal_kernels,
            &self.functor_materials,
        ]
    }
    pub fn lists_mut(&mut self) -> [&mut Vec<Item>; 17] {
        [
            &mut self.functions,
            &mut self.kernels,
            &mut self.scalar_kernels,
            &mut self.aux_scalars,
            &mut self.bcs,
            &mut self.dg_kernels,
            &mut self.sources,
            &mut self.interface_kernels,
            &mut self.materials,
            &mut self.interface_materials,
            &mut self.aux_kernels,
            &mut self.postprocessors,
            &mut self.ics,
            &mut self.dampers,
            &mut self.constraints,
            &mut self.nodal_kernels,
            &mut self.functor_materials,
        ]
    }

    /// Names of the objects of a list that do not run.
    fn off(&self, list: usize) -> Vec<&str> {
        let runs = |k: usize, i: &Item| match &self.active {
            Some(a) if list != Self::POSTPROCESSORS => a[list][k],
            _ => i.p.bool("enable").unwrap_or(true),
        };
        (self.lists()[list].iter().enumerate())
            .filter(|(k, i)| !runs(*k, i))
            .map(|(_, i)| &*i.p.name)
            .collect()
    }

    /// Makes the present `enable` of every object count, and tells whether that changes any.
    /// Upstream does so before each solve only, except for user objects.
    pub fn activate(&mut self) -> bool {
        let on = |i: &Item| i.p.bool("enable").unwrap_or(true);
        let now = (self.lists().iter())
            .map(|l| l.iter().map(on).collect())
            .collect();
        let changed = self.active.as_ref() != Some(&now);
        self.active = Some(now);
        changed
    }

    /// Real parameters by path, for the postprocessors that report them.
    fn numbers(&self) -> BTreeMap<String, f64> {
        let asks = |i: &Item| i.p.class == "RealControlParameterReporter";
        if !self.postprocessors.iter().any(asks) {
            return BTreeMap::new();
        }
        let of = |i: &Item| -> Vec<(String, f64)> {
            (i.p.decls().iter())
                .filter(|d| d.ty == mrs_params::Ty::Real)
                .filter_map(|d| Some((format!("{}/{}", i.p.path, d.name), i.p.real(d.name).ok()?)))
                .collect()
        };
        (self.lists().into_iter().flatten()).flat_map(of).collect()
    }

    /// Takes the terms of disabled objects out. Postprocessors and user objects keep their
    /// places, since others refer to these, but no longer run.
    pub fn drop_disabled(
        &self,
        physics: &mut Physics,
        aux: &mut Vec<AuxTerm>,
        pps: &mut [PpTerm],
    ) -> Result<()> {
        let kernels = self.off(1);
        physics.kernels.retain(|k| !kernels.contains(&&*k.name));
        physics.lumped.retain(|k| !kernels.contains(&&*k.0));
        let scalars = self.off(2);
        physics.scalars.retain(|k| !scalars.contains(&&*k.name));
        let bcs = self.off(4);
        physics.side_bcs.retain(|k| !bcs.contains(&&*k.name));
        physics.nodal_bcs.retain(|k| !bcs.contains(&&*k.name));
        let nodal = self.off(15);
        physics.nodes.retain(|k| !nodal.contains(&&*k.name));
        let (dg, interface) = (self.off(5), self.off(7));
        physics.faces.retain(|k| {
            let list = match k.on {
                Faces::Inside(_) => &dg,
                Faces::Of(_) => &interface,
            };
            !list.contains(&&*k.name)
        });
        let sources = self.off(6);
        physics.points.retain(|k| !sources.contains(&&*k.term.name));
        let materials = self.off(8);
        physics.materials.retain(|k| !materials.contains(&&*k.name));
        let (terms, scalars) = (self.off(10), self.off(3));
        aux.retain(|k| ![&terms, &scalars].iter().any(|l| l.contains(&&*k.name)));
        let idle = self.off(11);
        for p in pps.iter_mut().filter(|p| idle.contains(&&*p.name)) {
            p.on = Exec(0);
        }
        let gap = |i: &&Item| matches!(i.class.build, Builder::GapSource(_));
        let fixed = (self.sources.iter().filter(gap))
            .chain(&self.interface_materials)
            .chain(&self.functor_materials);
        for i in fixed {
            if !i.p.bool("enable").unwrap_or(true) {
                return Err(control::cannot_disable(i));
            }
        }
        Ok(())
    }

    /// Builds all objects, disabled ones included. `functions` are those of an earlier call,
    /// if none has changed since.
    pub fn make(
        &self,
        set: &Setting,
        functions: Option<BTreeMap<String, FunctionRef>>,
        env: &mut Env,
        aux: &mut Vec<VarSpec>,
    ) -> Result<Made<'_>> {
        let (mesh, solution) = (set.mesh, set.solution);
        env.numbers = self.numbers();
        match functions {
            Some(f) => env.functions = f,
            None => build_functions(&self.functions, env)?,
        }
        env.divisions.clear();
        for i in &self.divisions {
            let mut b = Build::new(&i.p, env);
            let Builder::Division(make) = i.class.build else {
                return Err(wrong(i));
            };
            let made = make(&mut b)?;
            env.divisions.insert(i.p.name.clone(), made);
        }
        build_functors(&self.functor_materials, mesh, env)?;

        let mut physics = Physics {
            coord: env.coord,
            displacements: displaced_by(&env.displacements, solution, aux)?,
            ..Physics::default()
        };
        let mut requests: Vec<Request> = Vec::new();
        let mut readers: Vec<Reads> = Vec::new();
        let mut declared =
            build_materials(&self.materials, mesh, env, &mut physics, &mut requests)?;
        let behind = blocks_behind(mesh);
        let mut built = Vec::new();
        let mut interface_properties = Vec::new();
        for i in &self.interface_materials {
            let on = interface(i, mesh)?;
            let Builder::FaceMaterial(make) = i.class.build else {
                return Err(wrong(i));
            };
            let mut b = Build::new(&i.p, env);
            let obj = make(&mut b)?;
            requests.extend(face_requests(&b, mesh, &behind, &on));
            let term = FaceMaterialTerm {
                obj,
                offsets: b.offsets,
                boundaries: on,
            };
            let supplied = (
                i.p.name.clone(),
                b.declared.clone(),
                term.boundaries.clone(),
            );
            interface_properties.push(supplied);
            built.push((term, b.used, b.declared));
        }
        let needs: Vec<Vec<usize>> = (built.iter())
            .map(|a| {
                (0..built.len())
                    .filter(|&j| built[j].2.iter().any(|d| a.1.contains(d)))
                    .collect()
            })
            .collect();
        let order = graph::order("Materials", &located(&self.interface_materials), &needs)?;
        let mut built: Vec<Option<_>> = built.into_iter().map(Some).collect();
        for (term, _, names) in order.into_iter().filter_map(|i| built[i].take()) {
            declared.push((names, Vec::new(), term.boundaries.clone()));
            physics.face_materials.push(term);
        }
        let added = matout::add(
            &self.materials,
            set.outputs,
            set.everything,
            set.print,
            mesh,
            env,
            aux,
        )?;

        let (pp_terms, pp_order, side_users) = build_postprocessors(
            &self.postprocessors,
            mesh,
            (solution, aux),
            env,
            &mut requests,
            &mut readers,
        )?;
        for (name, d) in &env.divisions {
            if let Some(text) = d.overlap(&env.started) {
                let text = format!("MeshDivisions/{name}: {text}");
                if env.strict {
                    return Err(Error::input(text));
                }
                env.warnings.push(text);
            }
        }

        let mut saves = tags::Saves::default();
        for (k, comp) in components(&self.kernels, env)? {
            let mut b = Build::new(&k.p, env);
            b.comp = comp;
            let v = own_variable(&b, true)?;
            let ids = object_blocks(&k.p, mesh, &solution[v])?;
            if let Builder::Lumped = k.class.build {
                physics.lumped.push((k.p.name.clone(), v, ids));
                continue;
            }
            let Builder::Weak(make) = k.class.build else {
                return Err(wrong(k));
            };
            let obj = make(&mut b)?;
            check_coupled(&b, &ids, solution, aux)?;
            requests.push(Request::new(&b, &ids, None));
            let own = saves.tags(k, &mut b, v, None, (solution, aux))?;
            let mut new = terms(k, v, obj, b.extra, &ids)?;
            new[0].tags = own;
            (physics.classes).insert(k.p.name.clone(), k.class.name);
            physics.kernels.extend(new);
        }
        for (k, comp) in components(&self.dg_kernels, env)? {
            let mut b = Build::new(&k.p, env);
            b.comp = comp;
            let v = own_variable(&b, true)?;
            let ids = object_blocks(&k.p, mesh, &solution[v])?;
            let Builder::Face(make) = k.class.build else {
                return Err(wrong(k));
            };
            let obj = make(&mut b)?;
            requests.push(Request::new(&b, &ids, None));
            let (mut excluded, mut unknown) = (Vec::new(), Vec::new());
            for n in k.p.strs("exclude_boundary") {
                match mesh
                    .boundary_id(&n)
                    .filter(|id| mesh.side_sets.contains_key(id))
                {
                    Some(id) => excluded.push(id),
                    None => unknown.push(n),
                }
            }
            if !unknown.is_empty() {
                return Err(k.p.err("exclude_boundary", format_args!("DGKernel '{}' contains the following boundary names that do not exist on the mesh: {}", k.p.name, unknown.join(", "))));
            }
            let mut except: Vec<(u32, u8)> = (excluded.iter())
                .filter_map(|id| mesh.side_sets.get(id))
                .flatten()
                .copied()
                .collect();
            except.sort_unstable();
            let own = saves.tags(k, &mut b, v, None, (solution, aux))?;
            physics.faces.push(FaceTerm {
                name: k.p.name.clone(),
                obj,
                vars: [Some(v); 2],
                except,
                on: Faces::Inside(ids),
                time: k.class.time,
                moved: moves(&k.p)?,
                tags: [own; 2],
            });
        }
        let mut facing = Vec::new();
        for (k, comp) in components(&self.interface_kernels, env)? {
            let on = interface(k, mesh)?;
            let mut b = Build::new(&k.p, env);
            b.comp = comp;
            let v = own_variable(&b, true)?;
            let there = b.coupled_component("neighbor_var")?;
            facing.push((k, on.clone(), v, there));
            let there = match there {
                Coupled::Sol(w) => Some(w),
                _ => None,
            };
            let Builder::Face(make) = k.class.build else {
                return Err(wrong(k));
            };
            let obj = make(&mut b)?;
            requests.extend(face_requests(&b, mesh, &behind, &on));
            let mut own = [k.tags; 2];
            for (side, var) in [Some(v), there].into_iter().enumerate() {
                if let Some(var) = var {
                    own[side] = saves.tags(k, &mut b, var, Some(side), (solution, aux))?;
                }
            }
            physics.faces.push(FaceTerm {
                name: k.p.name.clone(),
                obj,
                vars: [Some(v), there],
                tags: own,
                except: Vec::new(),
                on: Faces::Of(on),
                time: k.class.time,
                moved: moves(&k.p)?,
            });
        }
        for (k, comp) in components(&self.nodal_kernels, env)? {
            let mut b = Build::new(&k.p, env);
            b.comp = comp;
            let v = own_variable(&b, true)?;
            let Builder::Nodal(make) = k.class.build else {
                return Err(wrong(k));
            };
            if !solution[v].fe.is_nodal() {
                return Err(Error::not_ported(
                    "nodal kernels for variables without values at nodes are not ported yet",
                )
                .at(&k.p.loc));
            }
            let obj = make(&mut b)?;
            let tags = saves.tags(k, &mut b, v, None, (solution, aux))?;
            let (blocks, mut nodes) = match boundaries_on(&k.p, mesh, true)? {
                Some(ids) => {
                    readers.push(Reads::new(&b, &ids, On::Nodes, Some(Coupled::Sol(v))));
                    // as upstream, once for each of the boundaries
                    let sets = ids.iter().filter_map(|i| mesh.node_sets.get(i));
                    (Vec::new(), sets.flatten().copied().collect())
                }
                None => {
                    let ids = object_blocks(&k.p, mesh, &solution[v])?;
                    let mut nodes: Vec<u32> = (0..mesh.n_elems())
                        .filter(|&e| ids.contains(&mesh.subdomain[e]))
                        .flat_map(|e| mesh.elem(e).iter().copied())
                        .collect();
                    nodes.sort_unstable();
                    nodes.dedup();
                    (ids, nodes)
                }
            };
            let without = match k.p.declares("exclude_boundaries") {
                true => mesh
                    .resolve_boundaries(&k.p.strs("exclude_boundaries"))
                    .map_err(|e| e.at(k.p.loc_of("exclude_boundaries")))?,
                false => Vec::new(),
            };
            let moved = moves(&k.p)?;
            let term = |obj, nodes| NodeTerm {
                name: k.p.name.clone(),
                obj,
                var: v,
                nodes,
                blocks: blocks.clone(),
                time: k.class.time,
                moved,
                tags,
            };
            if !without.is_empty() {
                let sets = without.iter().filter_map(|i| mesh.node_sets.get(i));
                let out: BTreeSet<u32> = sets.flatten().copied().collect();
                let there = nodes.iter().copied().filter(|n| out.contains(n)).collect();
                nodes.retain(|n| !out.contains(n));
                let free = mrs_objects::unbound(Coupled::Sol(v));
                physics.nodes.push(term(free, there));
            }
            physics.nodes.push(term(obj, nodes));
        }
        for (k, comp) in components(&self.scalar_kernels, env)? {
            let mut b = Build::new(&k.p, env);
            b.comp = comp;
            let v = own_variable(&b, true)?;
            let Builder::Weak(make) = k.class.build else {
                return Err(wrong(k));
            };
            let obj = make(&mut b)?;
            physics.scalars.extend(terms(k, v, obj, vec![], &[])?);
        }
        for i in self.ics.iter().filter(|i| i.p.is_set("boundary")) {
            let nodal = match Build::new(&i.p, env).own()?.first() {
                Some(&Coupled::Sol(v)) => solution[v].fe.is_nodal(),
                Some(&Coupled::Aux(v)) => aux[v].fe.is_nodal(),
                _ => true,
            };
            if !nodal {
                return Err(i.p.obj_err("You are trying to set a boundary restricted variable on non-nodal variable. That is not allowed."));
            }
        }
        for (k, comp) in components(&self.bcs, env)? {
            let mut b = Build::new(&k.p, env);
            b.comp = comp;
            let v = own_variable(&b, true)?;
            let nodal = k.class.base == Base::NodalBc;
            let ids = boundaries_on(&k.p, mesh, nodal)?.ok_or_else(|| {
                Error::input(format!(
                    "missing required parameter '{}/boundary'",
                    k.p.path
                ))
                .at(&k.p.loc)
            })?;
            match k.class.build {
                Builder::Weak(make) => {
                    let obj = make(&mut b)?;
                    readers.push(Reads::new(&b, &ids, On::Sides, None));
                    let blocks = side_blocks(mesh, &ids);
                    if let Some(o) = blocks.iter().find(|&&o| !solution[v].on_block(o)) {
                        return Err(k.p.obj_err(format_args!(
                        "This boundary condition is being executed outside the domain of definition of its variable (block {o})"
                    )));
                    }
                    requests.push(Request::new(&b, &blocks, Some(&ids)));
                    let flux = b.gives_flux;
                    let own = saves.tags(k, &mut b, v, None, (solution, aux))?;
                    if flux && own != Default::default() {
                        return Err(Error::not_ported(
                            "tags of a condition that gives its flux to another side are not ported yet",
                        )
                        .at(&k.p.loc));
                    }
                    let mut new = terms(k, v, obj, b.extra, &ids)?;
                    new[0].flux = flux;
                    new[0].tags = own;
                    physics.side_bcs.extend(new);
                }
                Builder::Nodal(make) => {
                    if !solution[v].fe.is_nodal() {
                        return Err(k.p.err(
                        "variable",
                        format_args!(
                            "Trying to use nodal boundary condition '{}' on a non-nodal variable '{}'",
                            k.p.name, solution[v].name
                        ),
                    ));
                    }
                    let obj = make(&mut b)?;
                    let own = Some(Coupled::Sol(v));
                    readers.push(Reads::new(&b, &ids, On::Nodes, own));
                    let tags = saves.tags(k, &mut b, v, None, (solution, aux))?;
                    physics.nodal_bcs.push(NodalTerm {
                        name: k.p.name.clone(),
                        obj,
                        var: v,
                        boundaries: ids,
                        moved: moves(&k.p)?,
                        tags,
                    });
                }
                _ => return Err(wrong(k)),
            }
        }
        for (i, comp) in components(&self.sources, env)? {
            let mut b = Build::new(&i.p, env);
            b.comp = comp;
            let var = own_variable(&b, true)?;
            match i.class.build {
                Builder::GapSource(make) => {
                    let gap = make(&mut b)?;
                    physics.sources.push(GapSource { gap, var });
                }
                Builder::Points(make) => {
                    let ids = object_blocks(&i.p, mesh, &solution[var])?;
                    let made = make(&mut b)?;
                    requests.push(Request::new(&b, &ids, None));
                    let term = terms(i, var, made.obj, vec![], &ids)?.swap_remove(0);
                    physics
                        .points
                        .push(point_term(i, term, &made.at, made.moving)?);
                }
                _ => return Err(wrong(i)),
            }
        }
        // scalar variables first, as in MOOSE
        let mut aux_terms = build_aux(
            &self.aux_scalars,
            mesh,
            (solution, aux),
            env,
            &mut requests,
            &mut readers,
            &mut physics.interfaces,
        )?;
        aux_terms.extend(build_aux(
            &self.aux_kernels,
            mesh,
            (solution, aux),
            env,
            &mut requests,
            &mut readers,
            &mut physics.interfaces,
        )?);
        aux_terms.extend(added.terms);
        let (indicators, markers) = self.estimators(set, env, aux, &mut requests)?;
        let ic_terms = build_ics(&self.ics, mesh, solution, aux, &pp_terms, env)?;
        let mut dampers = Vec::new();
        for i in &self.dampers {
            let mut b = Build::new(&i.p, env);
            let Builder::Damper(make) = i.class.build else {
                return Err(wrong(i));
            };
            let term = DamperTerm {
                name: i.p.name.clone(),
                obj: make(&mut b)?,
                var: match i.p.declares("variable") {
                    true => own_variable(&b, true)?,
                    false => 0,
                },
                least: i.p.real("min_damping")?,
            };
            dampers.push(term);
        }
        let idle = self.off(Self::DAMPERS);
        dampers.retain(|d: &DamperTerm| !idle.contains(&&*d.name));
        let mut ties = Vec::new();
        for i in &self.constraints {
            let mut b = Build::new(&i.p, env);
            if let Builder::Mortar(make) = i.class.build {
                crate::mortars::add(
                    (i, make),
                    mesh,
                    (solution, aux),
                    env,
                    &mut physics,
                    &mut requests,
                )?;
                continue;
            }
            let Builder::Tie(make) = i.class.build else {
                return Err(wrong(i));
            };
            let own = own_variable(&b, true)?;
            let across = i.p.declares("primary_variable");
            let param = ["variable_secondary", "primary_variable"][usize::from(across)];
            let other = match i.p.is_set(param) {
                true => b.elsewhere(param)?,
                false => Coupled::Sol(own),
            };
            let Coupled::Sol(other) = other else {
                return Err(i.p.err(param, "a solver variable is needed here"));
            };
            ties.push(TieTerm {
                name: i.p.name.clone(),
                ties: make(&mut b)?,
                primary: if across { other } else { own },
                secondary: if across { own } else { other },
            });
        }
        let idle = self.off(Self::CONSTRAINTS);
        ties.retain(|t: &TieTerm| !idle.contains(&&*t.name));
        (physics.mortars).retain(|t| !idle.contains(&&*t.name));
        physics.n_props = env.props.n;
        physics.remembered.clone_from(&env.remembered);
        physics.grad_dot = env.grad_dot;
        physics.sizes = env.sizes;
        physics.nonlocal = env.nonlocal;
        Ok(Made {
            physics,
            saves: saves.0,
            aux: aux_terms,
            pps: pp_terms,
            pp_order,
            ics: ic_terms,
            dampers,
            ties,
            hidden: added.hidden,
            requests,
            readers,
            declared,
            side_users,
            facing,
            interface_properties,
            indicators,
            markers,
        })
    }
}

/// The variables that displace the mesh; each must have a value at every node.
fn displaced_by(names: &[String], solution: &[VarSpec], aux: &[VarSpec]) -> Result<Vec<Coupled>> {
    let mut out = Vec::new();
    for n in names {
        let here = |of: &[VarSpec]| of.iter().position(|v| v.name == *n);
        let (v, spec) = match (here(solution), here(aux)) {
            (Some(i), _) => (Coupled::Sol(i), &solution[i]),
            (_, Some(i)) => (Coupled::Aux(i), &aux[i]),
            _ => {
                return Err(Error::input(format!(
                    "Undefined variable '{n}' used for displacements!"
                )));
            }
        };
        if !spec.fe.is_nodal() {
            return Err(Error::input(format!(
                "The displacement variable '{n}' has no degrees of freedom on some mesh nodes, so the displaced mesh cannot be updated from it"
            )));
        }
        out.push(v);
    }
    if out.len() > 3 {
        return Err(Error::input("a mesh has at most three displacements"));
    }
    Ok(out)
}
