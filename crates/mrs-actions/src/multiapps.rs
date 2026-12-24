// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[MultiApps]`: sub-applications and their input files. Ported from
//! `framework/src/multiapps` and `CommandLine.C`.

use crate::{Options, Reader, exec_flags, transfers};
use mrs_core::{Error, Result};
use mrs_exec::{Exec, Frame, Problem};
use mrs_hit::Node;
use mrs_mesh::Mesh;
use mrs_multiapp::{Apps, Kind, MultiApp, Settings, Together, Whole};
use mrs_params::{InputParameters, Ty, unknown_object};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::Arc;

pub(crate) const CLASSES: [&str; 3] = [CENTROIDS, WHOLE, TOGETHER];
const CENTROIDS: &str = "CentroidMultiApp";
const WHOLE: &str = "FullSolveMultiApp";
const TOGETHER: &str = "TransientMultiApp";
/// Greatest number, where MOOSE has no limit.
const NEVER: f64 = f64::MAX;

/// What an application learns from its parent.
#[derive(Clone, Debug, Default)]
pub struct Child {
    /// Its name with that of all parents but the main application.
    pub name: String,
    /// Its name among the applications of its parent.
    pub own: String,
    /// Beginning of the names of its files.
    pub base: PathBuf,
    /// Number of parents.
    pub level: usize,
    pub time_offset: f64,
    /// The mesh of the parent, if it is used instead of an own one.
    pub mesh: Option<Arc<Mesh>>,
    /// How that mesh lies in space.
    pub frame: Frame,
    /// Moves the mesh to the position of the application.
    pub shift: Option<[f64; 3]>,
    /// Relaxation in the iteration of the parent: factor, variables, postprocessors.
    pub relaxation: (f64, Vec<String>, Vec<String>),
    /// The state comes from the checkpoint of the parent; true if the run recovers.
    pub going: Option<bool>,
}

/// Reads input files, later ones on top of earlier ones, and applies the parameters of the
/// command line that are not meant for a sub-application. Gives the tree and the names of the
/// variables that were used.
pub fn load(files: &[PathBuf], overrides: &[String]) -> Result<(Node, HashSet<String>)> {
    let Some(first) = files.first() else {
        return Err(Error::input("no input file"));
    };
    let mut root = mrs_hit::parse_file(first)?;
    for f in &files[1..] {
        let next = mrs_hit::parse_file(f)?;
        for text in mrs_hit::replaced(&next, &root) {
            println!("*** Info ***\n{text}\n");
        }
        mrs_hit::merge(&next, &mut root);
    }
    let own: Vec<String> = (overrides.iter())
        .filter_map(|o| match Target::of(o) {
            Target::All(rest) | Target::Here(rest) => Some(rest.to_string()),
            Target::App(..) => None,
        })
        .collect();
    mrs_hit::parse_with_overrides(&mut root, &own)?;
    mrs_hit::keep_active(&mut root)?;
    let used = mrs_hit::expand(&mut root)?.used;
    Ok((root, used))
}

/// Which application a parameter of the command line is for.
enum Target<'a> {
    Here(&'a str),
    /// `:Block/param=value`
    All(&'a str),
    /// `sub0:Block/param=value`
    App(&'a str, &'a str),
}
impl<'a> Target<'a> {
    fn of(arg: &'a str) -> Self {
        let name = arg.split('=').next().unwrap_or(arg);
        match name.find(':') {
            Some(0) => Self::All(&arg[1..]),
            Some(i) if !name[..i].contains('/') => Self::App(&arg[..i], &arg[i + 1..]),
            _ => Self::Here(arg),
        }
    }
    /// What the parameter becomes for a sub-application.
    fn within(arg: &str, multiapp: &str, app: &str) -> Option<String> {
        match Target::of(arg) {
            Target::All(rest) => Some(format!(":{rest}")),
            Target::App(n, rest) if n == multiapp || n == app => Some(rest.to_string()),
            _ => None,
        }
    }
}

fn multiapp() -> InputParameters {
    InputParameters::new()
        .def("enable", Ty::Bool, true, "Set the enabled status of the MooseObject.")
        .def("execute_on", Ty::Multi(transfers::EXEC), "TIMESTEP_BEGIN", "When the applications run")
        // read by none of the classes: transfers have their own
        .ignored(&["use_displaced_mesh"])
        .opt("positions", Ty::Reals, "The positions of the App locations.  Each set of 3 values will represent a Point.")
        .opt("positions_file", Ty::Strs, "Filename(s) that should be looked in for positions. Each set of 3 values in that file will represent a Point.")
        .def("output_in_position", Ty::Bool, false, "If true this will cause the output from the MultiApp to be 'moved' by its position vector")
        .def("run_in_position", Ty::Bool, false, "If true this will cause the mesh from the MultiApp to be 'moved' by its position vector")
        .req("input_files", Ty::Strs, "The input file for each App.")
        .def("bounding_box_inflation", Ty::Real, 0.01, "Relative amount to 'inflate' the bounding box of this MultiApp.")
        .opt("bounding_box_padding", Ty::Reals, "Additional padding added to the dimensions of the bounding box.")
        .def("global_time_offset", Ty::Real, 0.0, "The time offset relative to the parent application for the purpose of starting a subapp at a different time from the parent application.")
        .def("reset_time", Ty::Reals, "", "The time(s) at which to reset Apps given by the 'reset_apps' parameter.")
        .def("reset_apps", Ty::Ints, "", "The Apps that will be reset when 'reset_time' is hit.")
        .def("move_time", Ty::Real, NEVER, "The time at which Apps designated by move_apps are moved to move_positions.")
        .def("move_apps", Ty::Ints, "", "Apps to be moved at move_time to move_positions")
        .def("move_positions", Ty::Reals, "", "The positions corresponding to each move_app.")
        .def("cli_args", Ty::Strs, "", "Additional command line arguments to pass to the sub apps.")
        .opt("cli_args_files", Ty::Strs, "File names that should be looked in for additional command line arguments to pass to the sub apps.")
        .def("relaxation_factor", Ty::Real, 1.0, "Fraction of newly computed value to keep.Set between 0 and 2.")
        .range("relaxation_factor", "relaxation_factor>0 & relaxation_factor<2")
        .def("relaxed_variables", Ty::Strs, "", "List of subapp variables to relax during Multiapp coupling iterations")
        .def("transformed_variables", Ty::Strs, "", "List of subapp variables to use coupling algorithm on during Multiapp coupling iterations")
        .def("transformed_postprocessors", Ty::Strs, "", "List of subapp postprocessors to use coupling algorithm on during Multiapp coupling iterations")
        .def("keep_solution_during_restore", Ty::Bool, false, "Takes the final solution from the previous coupling iteration as the initial guess for the next one")
        .def("keep_aux_solution_during_restore", Ty::Bool, false, "Takes the final auxiliary solution from the previous coupling iteration as the initial guess for the next one")
        .def("no_restore", Ty::Bool, false, "True to turn off restore for this multiapp.")
        .def("max_multiapp_level", Ty::Uint, 10, "Integer set by user that will stop the simulation if the multiapp level exceeds it.")
        .def("clone_parent_mesh", Ty::Bool, false, "True to clone parent app mesh and use it for this MultiApp.")
        .def("clone_master_mesh", Ty::Bool, false, "True to clone parent app mesh and use it for this MultiApp.")
        .def("execution_order_group", Ty::Uint, 0, "Execution order group.")
        .opt("positions_objects", Ty::Strs, "The name of a Positions object that will contain the locations of the sub-apps created. This and 'positions(_file)' cannot be both supplied")
        // every ported class belongs to every application, and there is one process
        .ignored(&[
            "app_type",
            "library_path",
            "library_name",
            "library_load_dependencies",
            "max_procs_per_app",
            "min_procs_per_app",
            "wait_for_first_app_init",
            "control_tags",
        ])
}

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    Some(match class {
        WHOLE => multiapp()
            .def("keep_full_output_history", Ty::Bool, false, "Whether or not to keep the full output history when this multiapp has multiple entries")
            .def("ignore_solve_not_converge", Ty::Bool, false, "True to continue main app even if a sub app's solve does not converge.")
            .def("update_old_solution_when_keeping_solution_during_restore", Ty::Bool, true, "Whether to update the old solution vector (to the previous fixed point iteration solution) when keeping the solution during restore."),
        TOGETHER | CENTROIDS => {
            let p = multiapp()
                .def("sub_cycling", Ty::Bool, false, "Set to true to allow this MultiApp to take smaller timesteps than the rest of the simulation.")
                .def("interpolate_transfers", Ty::Bool, false, "Only valid when sub_cycling.  This allows transferred values to be interpolated over the time frame the MultiApp is executing over when sub_cycling")
                .def("detect_steady_state", Ty::Bool, false, "If true, then if/while sub-cycling ('sub_cycling = true'), a steady-state check will be performed for each child app.")
                .def("output_sub_cycles", Ty::Bool, false, "If true then every sub-cycle will be output.")
                .def("print_sub_cycles", Ty::Bool, true, "Toggle the display of sub-cycles on the screen.")
                .def("max_failures", Ty::Uint, 0, "Maximum number of solve failures tolerated while sub_cycling.")
                .def("tolerate_failure", Ty::Bool, false, "If true this MultiApp won't participate in dt decisions and will always be fast-forwarded to the current time.")
                .def("catch_up", Ty::Bool, false, "If true this will allow failed solves to attempt to 'catch up' using smaller timesteps.")
                .def("max_catch_up_steps", Ty::Real, 2.0, "Maximum number of steps to allow an app to take when trying to catch back up after a failed solve.");
            match class {
                CENTROIDS => p.opt("block", Ty::Strs, "The list of blocks (ids or names) whose centroids are the positions"),
                _ => p,
            }
        }
        _ => return None,
    })
}

fn triples(p: &InputParameters, name: &str) -> Result<Vec<[f64; 3]>> {
    let all = p.reals(name)?;
    if all.len() % 3 != 0 {
        return Err(p.err(
            name,
            "Number of entries in a vector of points must be a multiple of three",
        ));
    }
    Ok(all.chunks(3).map(|c| [c[0], c[1], c[2]]).collect())
}

fn text_of(p: &InputParameters, name: &str, file: &Path) -> Result<String> {
    std::fs::read_to_string(file).map_err(|e| {
        p.err(
            name,
            format_args!("Unable to open file \"{}\": {e}", file.display()),
        )
    })
}

/// Where the applications lie, and the input file of each.
fn places(
    r: &Reader,
    p: &InputParameters,
    parent: &Problem,
) -> Result<(Vec<[f64; 3]>, Vec<PathBuf>, Vec<usize>)> {
    let name = &p.name;
    let mesh = parent.asm.mesh();
    let files: Vec<PathBuf> = p
        .strs("input_files")
        .iter()
        .map(|f| p.file("input_files", &r.dir, f))
        .collect();
    if p.class == CENTROIDS {
        let mut on = Vec::new();
        for b in p.strs("block") {
            on.push(mesh.block_id(&b).ok_or_else(|| {
                p.err(
                    "block",
                    format_args!("The block '{b}' does not exist in the mesh"),
                )
            })?);
        }
        let mut at: Vec<[f64; 3]> = (0..mesh.n_elems())
            .filter(|&e| on.is_empty() || on.contains(&mesh.subdomain[e]))
            .map(|e| mesh.centroid(e))
            .collect();
        at.sort_by(|a, b| {
            (0..3).fold(std::cmp::Ordering::Equal, |o, k| {
                o.then(a[k].total_cmp(&b[k]))
            })
        });
        return Ok((at, files, Vec::new()));
    }
    let ways = ["positions", "positions_file", "positions_objects"];
    if ways.iter().filter(|w| p.is_set(w)).count() > 1 {
        return Err(p.obj_err("Only one 'positions' parameter may be specified"));
    }
    if p.is_set("positions_objects") {
        let lists = p.strs("positions_objects");
        if files.len() != 1 && files.len() != lists.len() {
            return Err(p.obj_err(format_args!("Number of input_files for MultiApp {name} must either be only one or match the number of positions_objects specified")));
        }
        let (mut at, mut inputs, mut counts) = (Vec::new(), Vec::new(), Vec::new());
        for (k, list) in lists.iter().enumerate() {
            let points = parent.positions(list, true)?;
            counts.push(points.len());
            if files.len() != 1 {
                inputs.extend(std::iter::repeat_n(files[k].clone(), points.len()));
            }
            at.extend(points);
        }
        return Ok((at, if files.len() == 1 { files } else { inputs }, counts));
    }
    if p.is_set("positions_file") {
        let lists = p.strs("positions_file");
        if files.len() != 1 && files.len() != lists.len() {
            return Err(p.obj_err(format_args!("Number of input_files for MultiApp {name} must either be only one or match the number of positions_file files")));
        }
        let (mut at, mut inputs, mut counts) = (Vec::new(), Vec::new(), Vec::new());
        for (k, list) in lists.iter().enumerate() {
            let text = text_of(p, "positions_file", &p.file("positions_file", &r.dir, list))?;
            let numbers: std::result::Result<Vec<f64>, _> = (text.lines())
                .map(|l| l.split('#').next().unwrap_or_default())
                .flat_map(|l| l.split([' ', ',', '\t']).filter(|w| !w.is_empty()))
                .map(str::parse)
                .collect();
            let numbers = numbers.ok().filter(|n| n.len() % 3 == 0).ok_or_else(|| {
                p.err(
                    "positions_file",
                    format_args!("Each point in file {list} must have 3 entries"),
                )
            })?;
            counts.push(numbers.len() / 3);
            at.extend(numbers.chunks(3).map(|c| [c[0], c[1], c[2]]));
            if files.len() != 1 {
                inputs.extend(std::iter::repeat_n(files[k].clone(), numbers.len() / 3));
            }
        }
        return Ok((at, if files.len() == 1 { files } else { inputs }, counts));
    }
    let at = match p.is_set("positions") {
        true => triples(p, "positions")?,
        false => vec![[0.0; 3]],
    };
    if at.len() < files.len() {
        return Err(p.obj_err(format_args!(
            "Not enough positions for the number of input files provided in MultiApp {name}"
        )));
    }
    if files.len() != 1 && files.len() != at.len() {
        return Err(p.obj_err("Number of positions and input files are not the same!"));
    }
    Ok((at, files, Vec::new()))
}

/// Arguments of every application (`readCommandLineArguments`, `getCommandLineArgs`).
fn arguments(
    r: &Reader,
    p: &InputParameters,
    n: usize,
    counts: &[usize],
) -> Result<Vec<Vec<String>>> {
    let mut param = "cli_args";
    let mut sets = sets_of(&p.strs("cli_args"));
    if p.is_set("cli_args_files") {
        if !sets.is_empty() {
            return Err(p.err(
                "cli_args",
                "'cli_args' and 'cli_args_files' cannot be specified simultaneously in MultiApp ",
            ));
        }
        param = "cli_args_files";
        let lists = p.strs(param);
        if lists.is_empty() {
            return Err(p.err(
                param,
                "You need to provide at least one commandLine argument file ",
            ));
        }
        let inputs = p.strs("input_files").len();
        if lists.len() != 1 && lists.len() != inputs {
            return Err(p.err(param, format_args!("The number of commandLine argument files {} for MultiApp {} must either be only one or match the number of input files {inputs}", lists.len(), p.name)));
        }
        for (k, list) in lists.iter().enumerate() {
            let text = text_of(p, param, &p.file(param, &r.dir, list))?;
            let lines: Vec<String> = text.lines().map(str::to_string).collect();
            if lines.is_empty() {
                return Err(p.err(
                    param,
                    format_args!(
                        "There is no commandLine argument in the commandLine argument file {list}"
                    ),
                ));
            }
            match counts.get(k) {
                Some(&n) if lines.len() == 1 => {
                    sets.extend(std::iter::repeat_n(lines[0].clone(), n));
                }
                Some(&n) if lines.len() != n => {
                    return Err(p.err(param, format_args!("The number of commandLine argument strings {} in the file {list} must either be only one or match the number of positions {n}", lines.len())));
                }
                _ => sets.extend(lines),
            }
        }
        if sets.len() != 1 && sets.len() != n {
            return Err(p.obj_err(format_args!(" The number of commandLine argument strings {} must either be only one or match the total number of sub apps {n}", sets.len())));
        }
    } else if sets.len() > 1 && sets.len() != n {
        return Err(p.err(
            param,
            "The number of items supplied must be 1 or equal to the number of sub apps.",
        ));
    }
    (0..n)
        .map(|i| {
            let all = sets.get(if sets.len() == 1 { 0 } else { i });
            let all = all.map(|s| s.trim()).unwrap_or_default();
            if all.is_empty() {
                return Ok(Vec::new());
            }
            let parts: Vec<String> = all.split(';').map(|a| a.trim().to_string()).collect();
            if parts.iter().any(String::is_empty) {
                return Err(p.err(param, "An empty MultiApp command line argument was provided. Your combined command line string has a ';' with no argument after it."));
            }
            Ok(parts)
        })
        .collect()
}

/// Puts vectors in quotes together again, which were taken apart at their spaces.
fn sets_of(words: &[String]) -> Vec<String> {
    let mut all: Vec<String> = Vec::new();
    let mut open = false;
    for w in words {
        match all.last_mut().filter(|_| open) {
            Some(last) => {
                last.push(' ');
                last.push_str(w);
            }
            None => all.push(w.clone()),
        }
        let quotes = w.chars().filter(|c| ['"', '\''].contains(c)).count();
        open ^= quotes % 2 == 1;
    }
    all
}

fn settings(p: &InputParameters, on: Exec, positions: Vec<[f64; 3]>) -> Result<Settings> {
    let numbers = |name: &str| -> Result<Vec<usize>> {
        (p.ints(name)?.into_iter())
            .map(|i| {
                usize::try_from(i)
                    .ok()
                    .filter(|&i| i < positions.len())
                    .ok_or_else(|| p.err(name, format_args!("there is no application {i}")))
            })
            .collect()
    };
    let reset = (p.reals("reset_time")?, numbers("reset_apps")?);
    if reset.0.is_empty() != reset.1.is_empty() {
        return Err(p.obj_err("reset_time and reset_apps may only be specified together"));
    }
    if !reset.0.is_sorted() {
        return Err(p.err(
            "reset_time",
            "List of reset times must be sorted in increasing order",
        ));
    }
    let (apps, to) = (numbers("move_apps")?, triples(p, "move_positions")?);
    if apps.len() != to.len() {
        return Err(p.obj_err(format_args!("The number of apps to move and the positions to move them to must be the same for MultiApp {}", p.name)));
    }
    let [own, placed] = ["output_in_position", "run_in_position"].map(|n| p.bool(n));
    let (own, placed) = (own?, placed?);
    if own && placed {
        return Err(p.err(
            "run_in_position",
            "Sub-apps are already displaced, so they are already output in position",
        ));
    }
    if placed && !apps.is_empty() {
        return Err(p.err(
            "run_in_position",
            "Moving apps and running apps in position is not supported",
        ));
    }
    let padding = triples(p, "bounding_box_padding")?;
    Ok(Settings {
        name: p.name.clone(),
        on,
        group: p.uint("execution_order_group")?,
        offset: p.real("global_time_offset")?,
        keep: [
            p.bool("keep_solution_during_restore")?,
            p.bool("keep_aux_solution_during_restore")?,
        ],
        no_restore: p.bool("no_restore")?,
        output_in_position: own,
        run_in_position: placed,
        inflation: p.real("bounding_box_inflation")?,
        padding: padding.first().copied().unwrap_or_default(),
        reset,
        moves: (p.real("move_time")?, apps.into_iter().zip(to).collect()),
        positions,
        lists: p.strs("positions_objects"),
    })
}

fn kind(p: &InputParameters) -> Result<Kind> {
    if p.class != WHOLE {
        let t = Together {
            sub_cycling: p.bool("sub_cycling")?,
            interpolate: p.bool("interpolate_transfers")?,
            detect_steady: p.bool("detect_steady_state")?,
            output: p.bool("output_sub_cycles")?,
            print: p.bool("print_sub_cycles")?,
            max_failures: p.uint("max_failures")?,
            tolerate_failure: p.bool("tolerate_failure")?,
            catch_up: match p.bool("catch_up")? {
                true => Some(p.real("max_catch_up_steps")?),
                false => None,
            },
        };
        let keep = p.bool("keep_solution_during_restore")?;
        let name = &p.name;
        if t.interpolate && !t.sub_cycling {
            return Err(p.err("interpolate_transfers", format_args!("MultiApp {name} is set to interpolate_transfers but is not sub_cycling!  That is not valid!")));
        }
        if t.sub_cycling && t.catch_up.is_some() {
            return Err(p.err("catch_up", format_args!("MultiApp {name} \"sub_cycling\" and \"catch_up\" cannot both be set to true simultaneously.")));
        }
        if t.sub_cycling && keep {
            return Err(p.err("keep_solution_during_restore", format_args!("In MultiApp {name} it doesn't make any sense to keep a solution during restore when doing sub_cycling.  Consider trying \"catch_up\" steps instead")));
        }
        if !t.sub_cycling && keep && t.catch_up.is_none() {
            return Err(p.err("keep_solution_during_restore", format_args!("In MultiApp {name} \"keep_solution_during_restore\" requires \"catch_up = true\".  Either disable \"keep_solution_during_restart\" or set \"catch_up = true\"")));
        }
        return Ok(Kind::Together(t));
    }
    let old = "update_old_solution_when_keeping_solution_during_restore";
    let keep = p.bool("keep_solution_during_restore")?;
    if keep && !p.is_set(old) {
        return Err(p.err(old, "Due to 'keep_solution_during_restore' parameter being true, which is an optimization for fixed point iterations, the unrestored solution will be kept as the starting solution for the next solve of the MultiApp. You must set this parameter to decide if this solution should be copied as the old solution at the beginning of the next time step, or not."));
    }
    if !keep && p.is_set(old) {
        return Err(p.err(old, "Should not be set if not keeping the solution during restore (keep_solution_during_restore=false)"));
    }
    Ok(Kind::Whole(Whole {
        keep_history: p.bool("keep_full_output_history")?,
        ignore_failure: p.bool("ignore_solve_not_converge")?,
        update_old: !keep || p.bool(old)?,
    }))
}

/// Builds the applications of the input and the transfers between them.
pub(crate) fn read(
    r: &Reader,
    options: &Options,
    base: &Path,
    parent: &Problem,
    going: Option<bool>,
) -> Result<Option<Apps>> {
    let mut all: Vec<(InputParameters, MultiApp)> = Vec::new();
    let level = options.child.as_ref().map_or(0, |c| c.level);
    for block in r.root.sections().filter(|s| s.name() == "MultiApps") {
        for b in r.active(block)? {
            let path = format!("MultiApps/{}", b.name());
            let class = b.str("type").ok_or_else(|| {
                Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
            })?;
            let p = schema(&class).ok_or_else(|| unknown_object(&class, "MultiApps", &b.loc))?;
            let mut p = r.block_of(&class, p, b, &path)?;
            p.name = b.name().to_string();
            if !p.bool("enable")? {
                continue;
            }
            if level + 1 > p.uint("max_multiapp_level")? {
                return Err(Error::input(
                    "Maximum multiapp level has been reached. This is likely caused by an infinite loop in your multiapp system. If additional multiapp levels are needed, max_multiapp_level can be specified in the MuliApps block.",
                ));
            }
            let mesh = parent.asm.shared_mesh();
            let (positions, files, counts) = places(r, &p, parent)?;
            strangers(options, &p.name, positions.len())?;
            let args = arguments(r, &p, positions.len(), &counts)?;
            let set = settings(&p, exec_flags(&p)?, positions)?;
            let kind = kind(&p)?;
            let make = maker(&p, &set, options, base, &mesh, files, args, going)?;
            all.push((p, MultiApp::new(set, kind, make, parent)?));
        }
    }
    let schemas: Vec<_> = all.iter().map(|(p, m)| (p, &m.set)).collect();
    let made = transfers::read(r, &schemas, parent)?;
    if all.is_empty() {
        return Ok(None);
    }
    Ok(Some(Apps {
        apps: all.into_iter().map(|a| a.1).collect(),
        transfers: made,
    }))
}

/// Refuses what the command line gives to applications that a MultiApp does not have.
fn strangers(options: &Options, multiapp: &str, n: usize) -> Result<()> {
    for o in &options.overrides {
        let Target::App(app, _) = Target::of(o) else {
            continue;
        };
        let number = app.strip_prefix(multiapp).map(str::parse::<usize>);
        if matches!(number, Some(Ok(i)) if i >= n) {
            let text = format!("unused command line parameter '{o}'");
            return Err(Error::input(text));
        }
    }
    Ok(())
}

/// How the applications are built, now and when they begin anew.
#[allow(clippy::too_many_arguments)]
fn maker(
    p: &InputParameters,
    set: &Settings,
    options: &Options,
    base: &Path,
    mesh: &Arc<Mesh>,
    files: Vec<PathBuf>,
    args: Vec<Vec<String>>,
    going: Option<bool>,
) -> Result<mrs_multiapp::Maker> {
    let clone = p.bool("clone_parent_mesh")? || p.bool("clone_master_mesh")?;
    let vars = match p.is_set("relaxed_variables") {
        true => p.strs("relaxed_variables"),
        false => p.strs("transformed_variables"),
    };
    let relaxation = (
        p.real("relaxation_factor")?,
        vars,
        p.strs("transformed_postprocessors"),
    );
    let (total, name) = (set.positions.len(), set.name.clone());
    let places = set.run_in_position.then(|| set.positions.clone());
    let (whole, base) = (p.class == WHOLE, base.to_path_buf());
    let going = going.filter(|&recover| !(whole && recover));
    if whole && going.is_some() && p.bool("no_restore")? {
        return Err(p.err(
            "no_restore",
            "The parent app is restarting, restoration cannot be disabled",
        ));
    }
    // an application that is built again later has no state to go on from
    let built = std::cell::RefCell::new(vec![false; set.positions.len()]);
    let mesh = clone.then(|| mesh.clone());
    let options = options.clone();
    Ok(Box::new(move |i, offset, parent: &Problem| {
        let own = MultiApp::name_of(&name, i, total);
        let above = options.child.as_ref();
        let mut inner = options.clone();
        inner.overrides = (args[i].iter().cloned())
            .chain((options.overrides.iter()).filter_map(|o| Target::within(o, &name, &own)))
            .collect();
        inner.child = Some(Child {
            name: match above {
                Some(c) => format!("{}_{own}", c.name),
                None => own.clone(),
            },
            base: format!("{}_{own}", base.display()).into(),
            level: above.map_or(0, |c| c.level) + 1,
            own,
            time_offset: offset,
            mesh: mesh.clone(),
            frame: parent.frame,
            shift: places.as_ref().map(|p| p[i]),
            relaxation: relaxation.clone(),
            going: going.filter(|_| !std::mem::replace(&mut built.borrow_mut()[i], true)),
        });
        inner.recover = None;
        inner.half_transient &= !whole;
        let file = &files[if files.len() == 1 { 0 } else { i }];
        run_options(&mut inner)?;
        let (root, used) = load(std::slice::from_ref(file), &inner.overrides)?;
        crate::build(&root, file, &inner, &used)
    }))
}

/// Arguments of an application that are options instead of parameters.
fn run_options(o: &mut Options) -> Result<()> {
    let (own, others): (Vec<String>, Vec<String>) =
        (std::mem::take(&mut o.overrides).into_iter()).partition(|a| a.starts_with('-'));
    o.overrides = others;
    for a in own {
        let mut words = a.split_whitespace();
        let name = words.next().unwrap_or_default();
        match name {
            "-w" | "--allow-unused" => o.allow_unused = true,
            "--error" => o.error_on_warning = true,
            "--error-unused" | "--no-color" | "--allow-warnings" => {}
            _ if name.starts_with("--") => {
                return Err(Error::not_ported(format!(
                    "command line option '{name}' of a sub-application is not ported yet"
                )));
            }
            _ => o.petsc.push((name.into(), words.next().map(Into::into))),
        }
    }
    Ok(())
}

/// Moves the time of a problem to that of the whole run, and names it.
pub(crate) fn settle(problem: &mut Problem, child: &Child) {
    problem.name.clone_from(&child.name);
    problem.prefix = format!("{}: ", child.name);
    problem.time_offset = child.time_offset;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vectors_of_arguments_stay_together() {
        let words: Vec<String> = ["A/b=\"1", "2\";c=3", "A/b='4", "5'"]
            .map(Into::into)
            .into();
        assert_eq!(sets_of(&words), ["A/b=\"1 2\";c=3", "A/b='4 5'"]);
    }

    #[test]
    fn arguments_reach_the_application_they_name() {
        let of = |a: &str| Target::within(a, "sub", "sub1");
        assert_eq!(of("sub:A/b=1").as_deref(), Some("A/b=1"));
        assert_eq!(of("sub1:in:A/b=1").as_deref(), Some("in:A/b=1"));
        assert_eq!(of("sub0:A/b=1"), None);
        assert_eq!(of("A/b=x:y"), None);
        assert_eq!(of(":A/b=1").as_deref(), Some(":A/b=1"));
    }
}
