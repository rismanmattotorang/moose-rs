// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[Transfers]`. Ported from `framework/src/transfers`.

use crate::{Reader, exec_flags};
use mrs_core::{Error, Result};
use mrs_exec::{Exec, Problem};
use mrs_multiapp::transfers as kinds;
use mrs_multiapp::{Exchange, Settings, Transfer};
use mrs_params::{InputParameters, Ty, unknown_object};

pub(crate) const CLASSES: [&str; 19] = [
    "MultiAppCloneReporterTransfer",
    "MultiAppCopyTransfer",
    "MultiAppGeneralFieldFunctorTransfer",
    "MultiAppGeneralFieldNearestLocationTransfer",
    "MultiAppGeneralFieldShapeEvaluationTransfer",
    "MultiAppGeneralFieldUserObjectTransfer",
    "MultiAppGeometricInterpolationTransfer",
    "MultiAppNearestNodeTransfer",
    "MultiAppPostprocessorInterpolationTransfer",
    "MultiAppPostprocessorToAuxScalarTransfer",
    "MultiAppPostprocessorTransfer",
    "MultiAppProjectionTransfer",
    "MultiAppReporterTransfer",
    "MultiAppScalarToAuxScalarTransfer",
    "MultiAppShapeEvaluationTransfer",
    "MultiAppUserObjectTransfer",
    "MultiAppVariableValueSamplePostprocessorTransfer",
    "MultiAppVariableValueSampleTransfer",
    "MultiAppVectorPostprocessorTransfer",
];

/// Flags of the objects that work with several applications.
pub(crate) const EXEC: &str = "NONE INITIAL LINEAR NONLINEAR_CONVERGENCE NONLINEAR POSTCHECK TIMESTEP_END TIMESTEP_BEGIN MULTIAPP_FIXED_POINT_ITERATION_END MULTIAPP_FIXED_POINT_END MULTIAPP_FIXED_POINT_BEGIN MULTIAPP_FIXED_POINT_CONVERGENCE FINAL CUSTOM POST_ADAPTIVITY SAME_AS_MULTIAPP TRANSFER ALWAYS";
const SAME: &str = "SAME_AS_MULTIAPP";

fn base() -> InputParameters {
    InputParameters::new()
        .def("enable", Ty::Bool, true, "Set the enabled status of the MooseObject.")
        .def("execute_on", Ty::Multi(EXEC), SAME, "When the transfer runs")
        .opt("multi_app", Ty::Str, "The name of the MultiApp to transfer data with")
        .opt("from_multi_app", Ty::Str, "The name of the MultiApp to receive data from")
        .opt("to_multi_app", Ty::Str, "The name of the MultiApp to transfer the data to")
        .opt("direction", Ty::Multi("to_multiapp from_multiapp between_multiapp"), "Whether this Transfer will be 'to' or 'from' a MultiApp, or bidirectional, by providing both FROM_MULTIAPP and TO_MULTIAPP.")
        .opt("execute_after_from_multiapp", Ty::Bool, "Whether to execute the transfer after the from_multiapp has executed when both share an execute_on flag.")
        .def("check_multiapp_execute_on", Ty::Bool, true, "When false the check between the multiapp and transfer execute on flags is not performed.")
        .def("displaced_source_mesh", Ty::Bool, false, "Whether or not to use the displaced mesh for the source mesh.")
        .def("displaced_target_mesh", Ty::Bool, false, "Whether or not to use the displaced mesh for the target mesh.")
        .def("skip_coordinate_collapsing", Ty::Bool, true, "Whether to skip coordinate collapsing (translation and rotation are still performed, only XYZ, RZ etc collapsing is skipped) when performing mapping and inverse mapping coordinate transformation operations. This parameter should only be set by users who really know what they're doing.")
        .only(&[("use_displaced_mesh", "false")])
        .ignored(&["control_tags"])
}

/// `addUserObjectExecutionCheckParam`
fn watched() -> InputParameters {
    watch(base())
}
fn watch(p: InputParameters) -> InputParameters {
    p.def("warn_source_object_execution_schedule", Ty::Bool, true, "Emit a warning when the transfer execution schedule is detected to lag information from the user object.")
}

/// `MultiAppConservativeTransfer`; without a source variable if the values are of an object.
fn conservative(source: bool) -> InputParameters {
    let p = base()
        .req("variable", Ty::Strs, "The auxiliary variable to store the transferred values in.")
        .opt("from_postprocessors_to_be_preserved", Ty::Strs, "The name of the Postprocessor in the from-app to evaluate an adjusting factor.")
        .def("to_postprocessors_to_be_preserved", Ty::Strs, "", "The name of the Postprocessor in the to-app to evaluate an adjusting factor.")
        .def("allow_skipped_adjustment", Ty::Bool, false, "If set to true, the transfer skips adjustment when from or to postprocessor values are either zero or have different signs. If set to false, an error is thrown when encountering these conditions.");
    match source {
        true => p.req(
            "source_variable",
            Ty::Strs,
            "The variable to transfer from.",
        ),
        false => p,
    }
}

/// `addBBoxFactorParam`
fn with_box(p: InputParameters) -> InputParameters {
    p.def(
        "bbox_factor",
        Ty::Real,
        1.0 + 1e-6,
        "Factor to inflate or deflate the source app bounding boxes",
    )
    .range("bbox_factor", "bbox_factor>0")
}

const USAGE: &str = "spatial_restriction matching_division matching_subapp_index none";

/// `MultiAppGeneralFieldTransfer`
fn general(source: bool) -> InputParameters {
    conservative(source)
        .def("bbox_factor", Ty::Real, 1.00000001, "Factor to inflate or deflate the source app bounding boxes")
        .range("bbox_factor", "bbox_factor>0")
        .opt("fixed_bounding_box_size", Ty::Reals, "Override source app bounding box size(s) for searches. App bounding boxes will still be  centered on the same coordinates. Only non-zero components passed will override.")
        .range("fixed_bounding_box_size", "fixed_bounding_box_size >= 0")
        .def("post_transfer_extrapolation", Ty::Enum("none nearest-valid-target"), "none", "Post treatment to apply to the field after the transfer")
        .opt("from_blocks", Ty::Strs, "Subdomain restriction to transfer from (defaults to all the origin app domain)")
        .opt("to_blocks", Ty::Strs, "Subdomain restriction to transfer to, (defaults to all the target app domain)")
        .opt("to_boundaries", Ty::Strs, "The boundary we are transferring to (if not specified, whole domain is used).")
        .def("elemental_boundary_restriction", Ty::Enum("nodes sides"), "sides", "Whether elemental variable boundary restriction is considered by element side or element nodes")
        .opt("from_mesh_division", Ty::Str, "Mesh division object on the origin application")
        .opt("to_mesh_division", Ty::Str, "Mesh division object on the target application")
        .def("from_mesh_division_usage", Ty::Enum(USAGE), "none", "How to use the source mesh division in the transfer. See object documentation for description of each option")
        .def("to_mesh_division_usage", Ty::Enum(USAGE), "none", "How to use the target mesh division in the transfer. See object documentation for description of each option")
        .def("source_variable_components", Ty::Ints, "", "The source array or vector variable component(s).")
        .def("target_variable_components", Ty::Ints, "", "The target array or vector variable component(s).")
        .def("greedy_search", Ty::Bool, false, "Whether or not to send a point to all the domains. If true, all the processors will be checked for a given point.The code will be slow if this flag is on but it will give a better solution.")
        .def("error_on_miss", Ty::Bool, true, "Whether or not to error in the case that a target point is not found in the source domain.")
        .def("use_bounding_boxes", Ty::Bool, true, "When set to false, bounding boxes will not be used to restrict the source of the transfer. Either source applications must be set using the from_mesh_division parameter, or a greedy search must be used.")
        .opt("use_nearest_position", Ty::Str, "Name of the the Positions object (in main app) such that transfers to/from a child application will work by finding the nearest position to a target and query only the app / points closer to this position than to any other position for the value to transfer.")
        .def("search_value_conflicts", Ty::Bool, false, "Whether to look for potential conflicts between two valid and different source values for any target point")
        .def("value_conflicts_output", Ty::Uint, 10, "Maximum number of conflicts to output if value-conflicts, from equidistant sources to a given transfer target location, search is turned on")
}
fn constant(p: InputParameters) -> InputParameters {
    p.def(
        "extrapolation_constant",
        Ty::Real,
        0.0,
        "Constant to use when no source app can provide a valid value for a target location.",
    )
}
fn nearest_app(p: InputParameters) -> InputParameters {
    p.def("use_nearest_app", Ty::Bool, false, "When True, transfers from a child application will work by finding the nearest (using the `position` + mesh centroid) sub-app and query that app for the value to transfer.")
}
fn containing(p: InputParameters) -> InputParameters {
    p.def("from_app_must_contain_point", Ty::Bool, false, "Wether on not the origin mesh must contain the point to evaluate data at. If false, this allows for interpolation between origin app meshes. Origin app bounding boxes are still considered so you may want to increase them with 'fixed_bounding_box_size'")
}

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    Some(match class {
        "MultiAppCopyTransfer" => base()
            .req("variable", Ty::Strs, "The auxiliary variable to store the transferred values in.")
            .req("source_variable", Ty::Strs, "The variable to transfer from.")
            .def("from_blocks", Ty::Strs, "", "Subdomain restriction to transfer from (defaults to all the origin app domain)")
            .def("to_blocks", Ty::Strs, "", "Subdomain restriction to transfer to, (defaults to all the target app domain)")
            .unported(&["from_solution_tag", "to_solution_tag"]),
        "MultiAppPostprocessorTransfer" => watched()
            .req("from_postprocessor", Ty::Str, "The name of the Postprocessor in the Master to transfer the value from.")
            .req("to_postprocessor", Ty::Str, "The name of the Postprocessor in the MultiApp to transfer the value to.  This should most likely be a Reporter Postprocessor.")
            .opt("reduction_type", Ty::Enum("average sum maximum minimum"), "The type of reduction to perform to reduce postprocessor values from multiple SubApps to a single value"),
        "MultiAppPostprocessorToAuxScalarTransfer" => watched()
            .req("from_postprocessor", Ty::Str, "The name of the Postprocessor to transfer the value from.")
            .req("to_aux_scalar", Ty::Str, "The name of the scalar AuxVariable to transfer the value to."),
        "MultiAppScalarToAuxScalarTransfer" => base()
            .req("source_variable", Ty::Str, "The name of the scalar variable to transfer the value from.")
            .req("to_aux_scalar", Ty::Str, "The name of the scalar auxiliary variable to transfer the value to."),
        "MultiAppVectorPostprocessorTransfer" => watched()
            .req("postprocessor", Ty::Str, "The name of the Postprocessors on the sub-app to transfer from/to.")
            .req("vector_postprocessor", Ty::Str, "The name of the VectorPostprocessor in the MultiApp to transfer values from/to.")
            .req("vector_name", Ty::Str, "Named vector quantity to transfer from/to in VectorPostprocessor."),
        "MultiAppVariableValueSampleTransfer" => base()
            .req("variable", Ty::Str, "The auxiliary variable to store the transferred values in.")
            .req("source_variable", Ty::Str, "The variable to transfer from."),
        "MultiAppVariableValueSamplePostprocessorTransfer" => base()
            .req("postprocessor", Ty::Str, "The name of the postprocessor in the MultiApp to transfer the value to.  This should most likely be a Reciever Postprocessor.")
            .req("source_variable", Ty::Str, "The variable to transfer from.")
            .def("source_variable_component", Ty::Uint, 0, "The component of source variable, may be non-zero for array variables.")
            .def("map_array_variable_components_to_child_apps", Ty::Bool, false, "When true, groups of sub-applications will be associated with different components of the supplied array variable in 'source_variable'. For instance, if there are 9 sub-applications and 3 components in the variable, sub-apps 0-2 will go to component 0, 3-5 will go to 1, and 6-8 will go to 2."),
        "MultiAppPostprocessorInterpolationTransfer" => base()
            .req("variable", Ty::Str, "The auxiliary variable to store the transferred values in.")
            .req("postprocessor", Ty::Str, "The Postprocessor to interpolate.")
            .def("num_points", Ty::Uint, 3, "The number of nearest points to use for interpolation.")
            .def("power", Ty::Real, 2.0, "The polynomial power to use for calculation of the decay in the interpolation.")
            .only(&[("interp_type", "inverse_distance")])
            .ignored(&["radius"]),
        "MultiAppReporterTransfer" => base()
            .req("from_reporters", Ty::Strs, "List of the reporter names (object_name/value_name) to transfer the value from.")
            .req("to_reporters", Ty::Strs, "List of the reporter names (object_name/value_name) to transfer the value to.")
            .opt("subapp_index", Ty::Uint, "The MultiApp object sub-application index to use when transferring to/from the sub-application.")
            .def("distribute_reporter_vector", Ty::Bool, false, "Transfer to/from a vector reporter from/to reporters on child applications."),
        "MultiAppGeneralFieldNearestLocationTransfer" => containing(general(true))
            .opt("from_boundaries", Ty::Strs, "The boundary we are transferring from (if not specified, whole domain is used).")
            .def("assume_nearest_app_holds_nearest_location", Ty::Bool, false, "When True, transfers from a child application will work by finding the nearest (using the `position` + mesh centroid) sub-app and query that app for the value to transfer.")
            .def("num_nearest_points", Ty::Uint, 1, "Number of nearest source (from) points will be chosen to construct a value for the target point. All points will be selected from the same origin mesh!")
            .def("group_subapps", Ty::Bool, false, "Whether to group source locations and values from all subapps when working with a nearest-position or source mesh-division")
            .def("source_type", Ty::Multi("nodes centroids variable_default"), "variable_default", "Where to get the source values from for each source variable"),
        "MultiAppGeneralFieldFunctorTransfer" => constant(containing(general(false)))
            .opt("from_boundaries", Ty::Strs, "The boundary we are transferring from (if not specified, whole domain is used).")
            .def("assume_nearest_app_holds_evaluation_location", Ty::Bool, false, "When True, transfers from a child application will work by finding the nearest (using the `position` + mesh centroid) sub-app and query that app for the value to transfer.")
            .def("num_nearest_points", Ty::Uint, 1, "Number of nearest source (from) points will be chosen to construct a value for the target point. All points will be selected from the same origin mesh!")
            .def("group_subapps", Ty::Bool, false, "Whether to group source locations and values from all subapps when working with a nearest-position or source mesh-division")
            .req("source_functors", Ty::Strs, "Functors providing the values to transfer to the target variables")
            .def("extrapolation_behavior", Ty::Enum("flat evaluate_oob nearest-node nearest-elem"), "nearest-node", "How to extrapolate the functors when a target point for the transfer is outside the domain of evaluation"),
        "MultiAppGeneralFieldShapeEvaluationTransfer" => constant(nearest_app(general(true))),
        "MultiAppGeneralFieldUserObjectTransfer" => {
            watch(containing(constant(nearest_app(general(false)))))
                .req("source_user_object", Ty::Str, "The UserObject you want to transfer values from. It must implement the SpatialValue() class routine")
        }
        "MultiAppNearestNodeTransfer" => with_box(conservative(true))
            .opt("source_boundary", Ty::Str, "The boundary we are transferring from (if not specified, whole domain is used).")
            .opt("target_boundary", Ty::Strs, "The boundary we are transferring to (if not specified, whole domain is used).")
            .def("fixed_meshes", Ty::Bool, false, "Set to true when the meshes are not changing (ie, no movement or adaptivity).  This will cache nearest node neighbors to greatly speed up the transfer."),
        "MultiAppShapeEvaluationTransfer" => with_box(conservative(true))
            .def("error_on_miss", Ty::Bool, false, "Whether or not to error in the case that a target point is not found in the source domain."),
        "MultiAppProjectionTransfer" => with_box(conservative(true))
            .def("proj_type", Ty::Enum("l2"), "l2", "The type of the projection.")
            .ignored(&["fixed_meshes"]),
        "MultiAppUserObjectTransfer" => watch(conservative(false))
            .req("user_object", Ty::Str, "The UserObject you want to transfer values from.  Note: This might be a UserObject from your MultiApp's input file!")
            .def("all_parent_nodes_contained_in_sub_app", Ty::Bool, false, "Set to true if every parent app node is mapped to a distinct point on one of the subApps during a transfer from sub App to Parent App. If parent app node cannot be found within bounding boxes of any of the subApps, an  error is generated.")
            .opt("all_master_nodes_contained_in_sub_app", Ty::Bool, "Set to true if every parent app node is mapped to a distinct point on one of the subApps during a transfer from sub App to Parent App. If parent app node cannot be found within bounding boxes of any of the subApps, an  error is generated.")
            .def("skip_bounding_box_check", Ty::Bool, false, "Skip the check if the to_elem is within the bounding box of the from_app.")
            .opt("block", Ty::Strs, "The block we are transferring to (if not specified, whole domain is used).")
            .opt("boundary", Ty::Strs, "The boundary we are transferring to (if not specified, whole domain is used unless 'block' parameter is used).")
            .def("nearest_sub_app", Ty::Bool, false, "When True, a from_multiapp transfer will work by finding the nearest (using the `location`) sub-app and query that for the value to transfer"),
        "MultiAppGeometricInterpolationTransfer" => conservative(true)
            .def("num_points", Ty::Uint, 3, "The number of nearest points to use for interpolation.")
            .def("power", Ty::Real, 2.0, "The polynomial power to use for calculation of the decay in the interpolation.")
            .def("interp_type", Ty::Enum("inverse_distance radial_basis"), "inverse_distance", "The algorithm to use for interpolation.")
            .def("radius", Ty::Real, -1.0, "Radius to use for radial_basis interpolation.  If negative then the radius is taken as the max distance between points.")
            .def("shrink_gap_width", Ty::Real, 0.0, "gap width with which we want to temporarily shrink mesh in transfering solution")
            .def("shrink_mesh", Ty::Enum("SOURCE TARGET"), "SOURCE", "Which mesh we want to shrink")
            .def("exclude_gap_blocks", Ty::Strs, "", "Gap subdomains we want to exclude when constructing/using virtually translated points")
            .def("distance_tol", Ty::Real, 1e-10, "If the distance between two points is smaller than distance_tol, two points will be considered as identical"),
        "MultiAppCloneReporterTransfer" => base()
            .req("from_reporters", Ty::Strs, "List of the reporter names (object_name/value_name) to transfer the value from.")
            .req("to_reporter", Ty::Str, "Reporter object to reference when declaring reporter values.")
            .opt("prefix", Ty::Str, "Use the supplied string as the prefix for reporter name rather than the transfer name.")
            .opt("reporter_type", Ty::Multi("bool integer real string"), "The type of the reporter on the sub-application. This parameter is not typically required, but if some processors do not have a sub-app, for instance if the max_procs_per_app parameter is used in the MultiApp, then this is required."),
        _ => return None,
    })
}

/// A sub-application by its parameters and settings.
type Of<'a> = (&'a InputParameters, &'a Settings);

struct Ends<'a> {
    from: Option<(usize, Of<'a>)>,
    to: Option<(usize, Of<'a>)>,
}
impl Ends<'_> {
    fn between(&self) -> bool {
        matches!((&self.from, &self.to), (Some(a), Some(b)) if a.0 != b.0)
    }
    fn both(&self) -> bool {
        self.from.is_some() && self.to.is_some() && !self.between()
    }
}

fn ends<'a>(p: &InputParameters, apps: &[Of<'a>]) -> Result<Ends<'a>> {
    let of = |param: &str| -> Result<Option<(usize, Of<'a>)>> {
        if !p.is_set(param) {
            return Ok(None);
        }
        let name = p.str(param)?;
        let k = apps.iter().position(|a| a.1.name == name).ok_or_else(|| {
            Error::input(format!("MultiApp \"{name}\" does not exists. A MultiApp getter was called before MultiApps have been constructed. If you are attempting to access this object in the constructor of another object then make sure that the MultiApp is constructed before the object using it."))
                .at(p.loc_of(param))
        })?;
        Ok(Some((k, apps[k])))
    };
    let way = p.strs("direction");
    let has = |w: &str| way.iter().any(|d| d.eq_ignore_ascii_case(w));
    if p.is_set("direction") && way.is_empty() {
        return Err(p.err("direction", "At least one direction is required"));
    }
    if p.is_set("direction") && (p.is_set("from_multi_app") || p.is_set("to_multi_app")) {
        return Err(p.err("direction", "The deprecated 'direction' parameter is not meant to be used in conjunction with the 'from_multi_app' or 'to_multi_app' parameters"));
    }
    if p.is_set("multi_app") {
        if has("between_multiapp") {
            return Err(p.err(
                "direction",
                "BETWEN_MULTIAPP transfers should be specified using to/from_multi_app",
            ));
        }
        let app = of("multi_app")?;
        return Ok(Ends {
            from: app.filter(|_| has("from_multiapp")),
            to: app.filter(|_| has("to_multiapp")),
        });
    }
    let e = Ends {
        from: of("from_multi_app")?,
        to: of("to_multi_app")?,
    };
    if p.is_set("direction") {
        return Err(p.err("direction", "The deprecated 'direction' parameter is meant to be used in conjunction with the 'multi_app' parameter"));
    }
    if e.from.is_none() && e.to.is_none() {
        return Err(p.obj_err("from_multi_app and/or to_multi_app must be specified"));
    }
    Ok(e)
}

/// Names of the transfers, and whether they run at first.
pub(crate) fn switches(r: &Reader) -> Result<Vec<(String, bool)>> {
    let mut all = Vec::new();
    for block in r.root.sections().filter(|s| s.name() == "Transfers") {
        for b in r.active(block)? {
            let on = b.str("enable").and_then(|s| mrs_hit::to_bool(&s));
            all.push((b.name().to_string(), on.unwrap_or(true)));
        }
    }
    Ok(all)
}

pub(crate) fn read(r: &Reader, apps: &[Of], parent: &Problem) -> Result<Vec<Transfer>> {
    let mut all = Vec::new();
    let mut said = [false; 3];
    for block in r.root.sections().filter(|s| s.name() == "Transfers") {
        for b in r.active(block)? {
            let path = format!("Transfers/{}", b.name());
            let class = b.str("type").ok_or_else(|| {
                Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
            })?;
            let p = schema(&class).ok_or_else(|| unknown_object(&class, "Transfers", &b.loc))?;
            let mut p = r.block_of(&class, p, b, &path)?;
            p.name = b.name().to_string();
            if !p.bool("enable")? && parent.steer.is_none() {
                continue;
            }
            let e = ends(&p, apps)?;
            if e.from.is_none() && p.class == "MultiAppUserObjectTransfer" {
                let name = p.str("user_object")?;
                if parent.pps.iter().any(|x| x.name == name && !x.spatial) {
                    return Err(p.obj_err(format_args!(
                        "{name} does not satisfy the Spatial UserObject interface!"
                    )));
                }
            }
            let (on, warnings) = schedule(&p, &e, &mut said)?;
            r.warnings.borrow_mut().extend(warnings);
            all.push(Transfer {
                name: p.name.clone(),
                on,
                from: e.from.map(|a| a.0),
                to: e.to.map(|a| a.0),
                after_source: !p.is_set("execute_after_from_multiapp")
                    || p.bool("execute_after_from_multiapp")?,
                plain: match turns(&p.class) {
                    true => None,
                    false => Some((p.class.clone(), p.bool("skip_coordinate_collapsing")?)),
                },
                exchange: exchange(&p, &e, parent)?,
            });
        }
    }
    Ok(all)
}

/// Transfers that follow the rotation and scale of applications (`usesMooseAppCoordTransform`).
fn turns(class: &str) -> bool {
    class.starts_with("MultiAppGeneralField")
        || matches!(
            class,
            "MultiAppProjectionTransfer"
                | "MultiAppGeometricInterpolationTransfer"
                | "MultiAppShapeEvaluationTransfer"
                | "MultiAppUserObjectTransfer"
                | "MultiAppNearestNodeTransfer"
                | "MultiAppPostprocessorInterpolationTransfer"
        )
}

/// Transfers are made before the physics, so their complaint about an unknown comes first.
pub(crate) fn check_targets(r: &Reader, unknowns: &[String]) -> Result<()> {
    for block in r.root.sections().filter(|s| s.name() == "Transfers") {
        for b in r.active(block)? {
            let sampled = b.str("type").as_deref()
                == Some("MultiAppVariableValueSamplePostprocessorTransfer");
            let into = b.str("source_variable").filter(|v| unknowns.contains(v));
            if sampled && b.str("from_multi_app").is_some() && into.is_some() {
                let text = format!(
                    "'Transfers/{}/source_variable': Variable must be an auxiliary variable",
                    b.name()
                );
                return Err(Error::input(text).at(&b.loc));
            }
        }
    }
    Ok(())
}

/// Flags on which a transfer runs, and what is odd about them. `said` keeps the warnings that
/// MOOSE gives only once.
fn schedule(p: &InputParameters, e: &Ends, said: &mut [bool; 3]) -> Result<(Exec, Vec<String>)> {
    let flags = p.strs("execute_on");
    let same = |f: &String| f.eq_ignore_ascii_case(SAME);
    let only_same = flags.len() == 1 && same(&flags[0]);
    let mut on = Exec(0);
    if flags.iter().any(same) {
        for (_, (_, s)) in e.from.iter().chain(&e.to) {
            on.0 |= s.on.0;
        }
        let rest: Vec<String> = flags.iter().filter(|f| !same(f)).cloned().collect();
        on.0 |= Exec::parse(&rest)
            .ok_or_else(|| p.err("execute_on", "a flag is not ported yet"))?
            .0;
    } else {
        on = exec_flags(p)?;
    }
    let check = p.bool("check_multiapp_execute_on")?;
    let after = "execute_after_from_multiapp";
    let mut warnings = Vec::new();
    let fits = |a: &Option<(usize, Of)>| a.as_ref().is_none_or(|a| only_same || a.1.1.on == on);
    if check {
        let (a, b) = (fits(&e.from), fits(&e.to));
        let (k, wrong, which) = match (&e.from, &e.to) {
            (Some(_), None) => (0, !a, "from_multi_app"),
            (None, _) => (1, !b, "to_multi_app"),
            _ => (2, !a && !b, "to_multi_app and from_multi_app"),
        };
        if wrong && !std::mem::replace(&mut said[k], true) {
            warnings.push(format!(
                "MultiAppTransfer execute_on flags do not match associated {which} execute_on flags"
            ));
        }
        if p.is_set(after) && e.from.is_some() && !fits(&e.from) {
            return Err(p.err(after, "This parameter is only obeyed when the from_multi_app and the transfer are executing on the same execute_on flag."));
        }
    }
    if !e.between() && p.is_set(after) {
        return Err(p.err(after, "This parameter is only intended for modifying the execution schedule of siblings transfers, e.g. transfers from a from_multi_app to a to_multi_app"));
    }
    if let (true, true, Some((_, (_, a))), Some((_, (_, b)))) = (check, e.between(), &e.from, &e.to)
        && (!p.is_set(after) || p.bool(after)?)
        && a.group >= b.group
        && a.on == b.on
        && fits(&e.from)
    {
        warnings.push(format!("{}/{after}: Transfer is set to execute after the 'from_multi_app' but the 'to_multi_app' is executing before or in the same 'execution_order_group' as the 'from_multi_app'. Thus the transfer is not actually executing in between the 'from_' and 'to_multi_app', but after both.\nfrom_multi_app execution order group: {}\nto_multi_app execution order group: {}\nYou can disable this warning by setting 'check_multiapp_execute_on' to false.", p.path, a.group, b.group));
    }
    Ok((on, warnings))
}

fn reporters(p: &InputParameters, name: &str) -> Result<Vec<(String, String)>> {
    (p.strs(name).iter())
        .map(|n| match n.split_once('/') {
            Some((a, b)) => Ok((a.to_string(), b.to_string())),
            None => Err(p.err(
                name,
                format_args!("The supplied name '{n}' must contain the '/' delimiter"),
            )),
        })
        .collect()
}

/// Postprocessors that a field transfer preserves.
fn conserve(p: &InputParameters, e: &Ends) -> Result<kinds::Conserve> {
    let (a, b) = (
        "from_postprocessors_to_be_preserved",
        "to_postprocessors_to_be_preserved",
    );
    let (from, to) = (p.strs(a), p.strs(b));
    if p.is_set(a) {
        if e.both() {
            return Err(p.err("direction", "This transfer is only unidirectional"));
        }
        if p.strs("variable").len() != 1 {
            return Err(p.err(
                "variable",
                " Support single variable only when the conservative capability is on ",
            ));
        }
        let apps = |x: &Option<(usize, Of)>| x.as_ref().map_or(0, |a| a.1.1.positions.len());
        if let (Some(_), None) = (&e.to, &e.from) {
            if from.len() != apps(&e.to) && from.len() != 1 {
                return Err(p.err(a, "Number of from-postprocessors should equal to the number of subapps, or use NearestPointIntegralVariablePostprocessor"));
            }
            if to.len() != 1 {
                return Err(p.err(b, "Number of to-postprocessors should equal to 1"));
            }
        }
        if let (None, Some(_)) = (&e.to, &e.from) {
            if from.len() != 1 {
                return Err(p.err(a, "Number of from Postprocessors should equal to 1"));
            }
            if to.len() != apps(&e.from) && to.len() != 1 {
                return Err(p.err(b, "Number of to Postprocessors should equal to the number of subapps, or use NearestPointIntegralVariablePostprocessor "));
            }
        }
    }
    if p.strs("variable").is_empty() {
        return Err(p.err("variable", "You need to specify at least one variable"));
    }
    Ok(kinds::Conserve::new(
        from,
        to,
        p.bool("allow_skipped_adjustment")?,
    ))
}

/// `MultiAppGeneralFieldTransfer` and the classes that follow from it.
fn general_exchange(p: &InputParameters, e: &Ends, parent: &Problem) -> Result<kinds::General> {
    let has = |name: &str| p.declares(name) && p.is_set(name);
    let flag = |name: &str| {
        if p.declares(name) {
            p.bool(name)
        } else {
            Ok(false)
        }
    };
    let list = |name: &str| {
        if p.declares(name) {
            p.strs(name)
        } else {
            Vec::new()
        }
    };
    let conserve = conserve(p, e)?;
    let functors = p.declares("source_functors");
    let from = list(if functors {
        "source_functors"
    } else {
        "source_variable"
    });
    let to = p.strs("variable");
    if functors && from.len() != to.len() {
        return Err(p.err(
            "source_functors",
            "Should be the same size as target 'variable'",
        ));
    }
    if from.len() != to.len() && p.declares("source_variable") {
        return Err(p.err(
            "variable",
            "The number of variables to transfer to and from should be equal",
        ));
    }
    let mut components = [Vec::new(), Vec::new()];
    for (k, (name, n, what)) in [
        ("source_variable_components", from.len(), "source"),
        ("target_variable_components", to.len(), "target"),
    ]
    .into_iter()
    .enumerate()
    {
        components[k] = p.ints(name)?.into_iter().map(|i| i as usize).collect();
        if !components[k].is_empty() && components[k].len() != n {
            return Err(p.err(
                name,
                format_args!("This parameter must be equal to the number of {what} variables"),
            ));
        }
    }
    let near = "use_nearest_position";
    let assumed = [
        "assume_nearest_app_holds_nearest_location",
        "assume_nearest_app_holds_evaluation_location",
    ];
    let app_param = (assumed.into_iter().find(|n| p.declares(n))).unwrap_or("use_nearest_app");
    let nearest_app = flag(app_param)?;
    let positions = if p.is_set(near) {
        Some(p.str(near)?)
    } else {
        None
    };
    if nearest_app {
        if positions.is_some() {
            return Err(p.err(
                app_param,
                "Cannot use nearest-app and nearest-position together",
            ));
        }
        if e.from.is_none() {
            return Err(p.err(
                app_param,
                "Should have a 'from_multiapp' when using the nearest-app informed search",
            ));
        }
    }
    let must = "from_app_must_contain_point";
    // evaluations of shape functions have no meaning outside of the mesh
    let contain = flag(must)?;
    let boxes = p.bool("use_bounding_boxes")?;
    let fixed = "fixed_bounding_box_size";
    let sized = p.is_set("bbox_factor") || p.is_set(fixed);
    if !contain && boxes && !sized && (nearest_app || positions.is_some() || has(must)) {
        parent.warn("Extrapolation (nearest-source options, outside-app source) parameters have been passed, but no subapp bounding box expansion parameters have been passed.")?;
    }
    if !boxes && sized {
        return Err(p.err("use_bounding_boxes", "Cannot pass additional bounding box parameters (sizes, expansion, etc) if we are not using bounding boxes"));
    }
    let mut width = [0.0; 3];
    if p.is_set(fixed) {
        let given = p.reals(fixed)?;
        (width.iter_mut().zip(given)).for_each(|(w, g)| *w = g);
    }
    let usage = |name: &str| -> Result<kinds::Usage> {
        Ok(match &*p.option(name)? {
            "SPATIAL_RESTRICTION" => kinds::Usage::Restriction,
            "MATCHING_DIVISION" => kinds::Usage::MatchDivision,
            "MATCHING_SUBAPP_INDEX" => kinds::Usage::MatchApp,
            _ => kinds::Usage::Unused,
        })
    };
    let name = |n: &str| p.is_set(n).then(|| p.str(n)).transpose();
    let usage = [
        usage("from_mesh_division_usage")?,
        usage("to_mesh_division_usage")?,
    ];
    let source = match &*p.class {
        "MultiAppGeneralFieldShapeEvaluationTransfer" => {
            if positions.is_some() && e.from.is_none() {
                return Err(p.err(
                    near,
                    "Cannot use nearest-position algorithm when sending from the main application",
                ));
            }
            if usage[0] == kinds::Usage::MatchDivision {
                return Err(p.err(
                    "from_mesh_division_usage",
                    "Matching division index is disabled for shape evaluation transfers",
                ));
            }
            kinds::Source::Shapes
        }
        "MultiAppGeneralFieldUserObjectTransfer" => {
            if to.len() != 1 {
                return Err(p.err(
                    "variable",
                    "Only one variable at a time is supported by this transfer",
                ));
            }
            if p.is_set("from_blocks") && !contain && !p.is_set("extrapolation_constant") {
                return Err(p.err(must, "Source block restriction cannot be used at the same type as allowing extrapolation of values for a user object transfer (with 'from_app_must_contain_point=false')  unless an extrapolation constant is provided (with 'extrapolation_constant')"));
            }
            if positions.is_some() && e.from.is_none() {
                return Err(p.err(
                    near,
                    "Cannot use nearest-position algorithm when sending from the main application",
                ));
            }
            kinds::Source::Object(p.str("source_user_object")?)
        }
        _ => {
            let group = p.bool("group_subapps")?;
            let divided = p.is_set("from_mesh_division") || p.is_set("to_mesh_division");
            if positions.is_some() && contain {
                return Err(p.err(near, "We do not support using both nearest positions matching and checking if target points are within an app domain because the KDTrees for nearest-positions matching are (currently) built with data from multiple applications."));
            }
            if positions.is_some() && divided {
                return Err(p.err(near, "Cannot use nearest positions with mesh divisions"));
            }
            if group && positions.is_none() && !p.is_set("from_mesh_division") {
                return Err(p.err("group_subapps", "This option is only available for using mesh divisions or nearest positions regions"));
            }
            if group
                && matches!(
                    usage[0],
                    kinds::Usage::MatchDivision | kinds::Usage::MatchApp
                )
            {
                return Err(p.err("group_subapps", "Cannot group subapps when considering nearest-location data as we would lose track of the division index of the source locations"));
            }
            if group && nearest_app {
                return Err(p.err("group_subapps", "When using the 'nearest child application' data, the source data (positions and values) are grouped on a per-application basis, so it cannot be agglomerated over all child applications.\nNote that the option to use nearest applications for source restrictions, but further split each child application's domain by regions closest to each position (here the the child application's centroid), 'group_subapps' = false, is also not available."));
            }
            if functors {
                let beyond = match &*p.option("extrapolation_behavior")? {
                    "FLAT" => kinds::Beyond::Nothing,
                    "EVALUATE_OOB" => kinds::Beyond::Itself,
                    "NEAREST-ELEM" => kinds::Beyond::Elem,
                    _ => kinds::Beyond::Node,
                };
                let spread = p.option("post_transfer_extrapolation")? != "NONE";
                for (set, what) in [
                    (p.is_set("extrapolation_constant"), "constant"),
                    (spread, "post-treatment"),
                ] {
                    if set && beyond != kinds::Beyond::Nothing {
                        return Err(p.err("extrapolation_behavior", format_args!("Flat (single-constant) extrapolation must be selected if an extrapolation {what} is specified")));
                    }
                }
                let closest = kinds::Closest {
                    types: Vec::new(),
                    count: p.uint("num_nearest_points")?,
                    group,
                };
                kinds::Source::Functors(beyond, closest)
            } else {
                let types: Vec<_> = (p.strs("source_type").iter())
                    .map(|t| match &*t.to_ascii_lowercase() {
                        "nodes" => kinds::Where::Nodes,
                        "centroids" => kinds::Where::Centroids,
                        _ => kinds::Where::Default,
                    })
                    .collect();
                if types.len() != from.len() {
                    return Err(p.obj_err("Not enough source types specified for this number of variables. Source types must be specified for transfers with multiple variables"));
                }
                kinds::Source::Closest(kinds::Closest {
                    types,
                    count: p.uint("num_nearest_points")?,
                    group,
                })
            }
        }
    };
    Ok(kinds::General {
        name: p.path.clone(),
        from,
        to,
        components,
        factor: p.real("bbox_factor")?,
        fixed: width,
        constant: match p.declares("extrapolation_constant") {
            true => p.real("extrapolation_constant")?,
            false => f64::INFINITY,
        },
        spread: p.option("post_transfer_extrapolation")? != "NONE",
        blocks: [p.strs("from_blocks"), p.strs("to_blocks")],
        boundaries: [list("from_boundaries"), p.strs("to_boundaries")],
        by_sides: p.option("elemental_boundary_restriction")? == "SIDES",
        divisions: [name("from_mesh_division")?, name("to_mesh_division")?],
        usage,
        greedy: p.bool("greedy_search")?,
        error_on_miss: p.bool("error_on_miss")?,
        boxes,
        nearest_app,
        positions,
        contain,
        conflicts: p.bool("search_value_conflicts")?,
        most: p.uint("value_conflicts_output")?,
        skip: p.bool("skip_coordinate_collapsing")?,
        moved: [
            p.bool("displaced_source_mesh")?,
            p.bool("displaced_target_mesh")?,
        ],
        source,
        conserve,
        points: Vec::new(),
        searched: false,
    })
}

/// The transfers of fields from before the general ones.
fn plain(p: &InputParameters, e: &Ends) -> Result<kinds::Plain> {
    let conserve = conserve(p, e)?;
    let to = p.strs("variable");
    let from = match p.declares("source_variable") {
        true => p.strs("source_variable"),
        false => Vec::new(),
    };
    let object = p.class == "MultiAppUserObjectTransfer";
    if p.class == "MultiAppShapeEvaluationTransfer" {
        if to.len() != from.len() {
            return Err(p.err(
                "variable",
                "The number of variables to transfer to and from should be equal",
            ));
        }
    } else if to.len() != 1 {
        return Err(p.err("variable", " Support single to-variable only"));
    } else if !object && from.len() != 1 {
        return Err(p.err("source_variable", " Support single from-variable only"));
    }
    let method = match &*p.class {
        "MultiAppNearestNodeTransfer" => kinds::Method::Nearest {
            source: p
                .is_set("source_boundary")
                .then(|| p.str("source_boundary"))
                .transpose()?,
            targets: p.strs("target_boundary"),
            fixed: p.bool("fixed_meshes")?,
            pairs: Vec::new(),
        },
        "MultiAppUserObjectTransfer" => {
            if p.is_set("block") && p.is_set("boundary") {
                return Err(
                    p.obj_err("Transfer can be either block- or boundary-restricted. Not both.")
                );
            }
            if e.between() {
                return Err(p.err(
                    "to_multi_app",
                    "Sibling multiapp transfer has not been implemented for this transfer.",
                ));
            }
            let old = "all_master_nodes_contained_in_sub_app";
            kinds::Method::Object {
                object: p.str("user_object")?,
                contained: p.bool(if p.is_set(old) {
                    old
                } else {
                    "all_parent_nodes_contained_in_sub_app"
                })?,
                skip_boxes: p.bool("skip_bounding_box_check")?,
                nearest: p.bool("nearest_sub_app")?,
                blocks: p.strs("block"),
                boundaries: p.strs("boundary"),
            }
        }
        "MultiAppShapeEvaluationTransfer" => kinds::Method::Shapes {
            error_on_miss: p.bool("error_on_miss")?,
        },
        "MultiAppProjectionTransfer" => kinds::Method::Projection,
        _ => kinds::Method::Interpolation(kinds::Interpolation {
            points: p.uint("num_points")?,
            power: p.real("power")?,
            radial: match &*p.option("interp_type")? {
                "RADIAL_BASIS" => Some(p.real("radius")?),
                _ => None,
            },
            gap: p.real("shrink_gap_width")?,
            shrink_target: p.option("shrink_mesh")? == "TARGET",
            exclude: p.strs("exclude_gap_blocks"),
            tolerance: p.real("distance_tol")?,
        }),
    };
    Ok(kinds::Plain {
        name: p.path.clone(),
        from,
        to,
        skip: p.bool("skip_coordinate_collapsing")?,
        moved: [
            p.bool("displaced_source_mesh")?,
            p.bool("displaced_target_mesh")?,
        ],
        factor: if p.declares("bbox_factor") {
            p.real("bbox_factor")?
        } else {
            1.0
        },
        conserve,
        method,
    })
}

fn exchange(p: &InputParameters, e: &Ends, parent: &Problem) -> Result<Box<dyn Exchange>> {
    let once = || match e.both() {
        true => Err(p.err("direction", "This transfer is only unidirectional")),
        false => Ok(()),
    };
    let (from, to) = (e.from.is_some(), e.to.is_some());
    Ok(match &*p.class {
        "MultiAppCopyTransfer" => Box::new(kinds::Copy {
            name: p.name.clone(),
            from: p.strs("source_variable"),
            to: p.strs("variable"),
            blocks: [p.strs("from_blocks"), p.strs("to_blocks")],
        }),
        "MultiAppPostprocessorTransfer" => {
            once()?;
            let how = "reduction_type";
            let text = match (from, to, p.is_set(how)) {
                (true, false, false) => {
                    "In MultiAppPostprocessorTransfer, must specify 'reduction_type' if 'from_multi_app' is set"
                }
                (false, true, true) => {
                    "Reduction is not supported for transfer from parent application"
                }
                (true, true, true) => "Reductions are not supported for multiapp sibling transfers",
                _ => "",
            };
            // the deprecated way to name the application is not checked
            if !text.is_empty() && !p.is_set("multi_app") {
                return Err(p.err(how, text));
            }
            let reduction = match p.is_set(how) {
                true => p.option(how)?,
                false => String::new(),
            };
            if from && !to && reduction.is_empty() {
                return Err(p.obj_err("Can't get here unless someone adds a new enum and fails to add it to this switch"));
            }
            Box::new(kinds::ValueToValue {
                from: p.str("from_postprocessor")?,
                to: p.str("to_postprocessor")?,
                reduction: match &*reduction {
                    "SUM" => kinds::Reduction::Sum,
                    "MAXIMUM" => kinds::Reduction::Maximum,
                    "MINIMUM" => kinds::Reduction::Minimum,
                    _ => kinds::Reduction::Average,
                },
            })
        }
        "MultiAppPostprocessorToAuxScalarTransfer" => {
            once()?;
            Box::new(kinds::ValueToScalar {
                from: p.str("from_postprocessor")?,
                to: p.str("to_aux_scalar")?,
            })
        }
        "MultiAppScalarToAuxScalarTransfer" => {
            once()?;
            Box::new(kinds::ScalarToScalar {
                from: p.str("source_variable")?,
                to: p.str("to_aux_scalar")?,
            })
        }
        "MultiAppVectorPostprocessorTransfer" => {
            once()?;
            Box::new(kinds::VectorOfValues {
                value: p.str("postprocessor")?,
                vector: p.str("vector_postprocessor")?,
                column: p.str("vector_name")?,
            })
        }
        "MultiAppVariableValueSampleTransfer" => {
            if e.both() || (from && to) {
                return Err(p.err("direction", "This transfer is only unidirectional"));
            }
            if from {
                return Err(p.err(
                    "from_multi_app",
                    "This transfer direction has not been implemented",
                ));
            }
            Box::new(kinds::SampledField {
                from: p.str("source_variable")?,
                to: p.str("variable")?,
            })
        }
        "MultiAppVariableValueSamplePostprocessorTransfer" => {
            if e.between() {
                return Err(p.obj_err("MultiAppVariableValueSamplePostprocessorTransfer has not been made to support sibling transfers"));
            }
            let name = p.str("source_variable")?;
            if from {
                let aux = parent.asm.aux();
                let many = parent.variables.iter().find(|v| v.0 == name);
                let v = aux.var(&name).or(match many.and_then(|v| v.1.first()) {
                    Some(mrs_objects::Coupled::Aux(v)) => Some(*v),
                    _ => None,
                });
                let spec = v.map(|v| &aux.vars[v]).or_else(|| {
                    let own = parent.asm.dofs();
                    own.var(&name).map(|v| &own.vars[v])
                });
                if spec.is_some_and(|s| s.fe.is_nodal() || s.fe.order != 0) {
                    return Err(p.err("source_variable", "Variable must be in CONSTANT MONOMIAL when transferring from a postprocessor from sub-apps."));
                }
                if v.is_none() {
                    return Err(p.err("source_variable", "Variable must be an auxiliary variable"));
                }
            }
            let map = "map_array_variable_components_to_child_apps";
            let groups = p.bool(map)?;
            let array = (parent.variables.iter()).any(|v| v.0 == name && v.1.len() > 1);
            if groups && !array {
                return Err(p.err(map, "'source_variable' must be an array variable when mapping array variable components to child applications."));
            }
            if groups && p.is_set("source_variable_component") {
                return Err(p.err(map, "'source_variable_component' is invalid when mapping array variable components to child applications."));
            }
            Box::new(kinds::SampledValue {
                name: p.name.clone(),
                variable: name,
                value: p.str("postprocessor")?,
                component: p.uint("source_variable_component")?,
                groups,
            })
        }
        "MultiAppPostprocessorInterpolationTransfer" => {
            if to {
                return Err(p.err(
                    "to_multi_app",
                    "Unused parameter; only from-MultiApp transfers are implemented",
                ));
            }
            let name = p.str("variable")?;
            let maps = [parent.asm.dofs(), parent.asm.aux()];
            if maps.iter().all(|m| m.var(&name).is_none()) {
                return Err(p.err("variable", format_args!("Unknown variable {name}")));
            }
            for map in maps {
                if let Some(v) = map.var(&name)
                    && let fe = map.vars[v].fe
                    && usize::from(fe.order) != usize::from(fe.is_nodal())
                {
                    return Err(p.err(
                        "variable",
                        "Must be either CONSTANT MONOMIAL or FIRST LAGRANGE",
                    ));
                }
            }
            Box::new(kinds::Interpolated {
                value: p.str("postprocessor")?,
                variable: name,
                points: p.uint("num_points")?,
                power: p.real("power")?,
            })
        }
        "MultiAppReporterTransfer" => {
            let (a, b) = (
                reporters(p, "from_reporters")?,
                reporters(p, "to_reporters")?,
            );
            if a.len() != b.len() {
                return Err(p.err(
                    "to_reporters",
                    "from_reporters and to_reporters must be the same size.",
                ));
            }
            if e.both() {
                return Err(p.err(
                    "direction",
                    "This transfer only supports a single direction.",
                ));
            }
            let spread = p.bool("distribute_reporter_vector")?;
            let app = match p.is_set("subapp_index") {
                true => Some(p.uint("subapp_index")?),
                false => None,
            };
            if from && to && app.is_some() {
                return Err(p.err("subapp_index", "The subapp_index parameter is not supported for transfers between two multiapps"));
            }
            let n = (e.from.as_ref().or(e.to.as_ref())).map_or(0, |a| a.1.1.positions.len());
            if app.is_some_and(|i| i >= n) {
                return Err(p.err("subapp_index", "The supplied sub-application index is greater than the number of sub-applications."));
            }
            if from && !to && app.is_none() && n > 1 && !spread {
                return Err(p.err(
                    "from_multi_app",
                    "subapp_index must be provided when more than one subapp is present.",
                ));
            }
            if from && to && spread {
                return Err(p.err(
                    "distribute_reporter_vector",
                    "Distributing reporter vectors is not implemented with sibling transfers.",
                ));
            }
            Box::new(kinds::Reporters {
                from: a,
                to: b,
                app,
                distribute: spread,
            })
        }
        "MultiAppCloneReporterTransfer" => {
            if p.is_set("multi_app") {
                return Err(p.err(
                    "multi_app",
                    "The multi_app parameter is no longer valid for this class, use to_multi_app",
                ));
            }
            if to {
                return Err(p.err(
                    "to_multi_app",
                    "Sibling or to_multiapp transfer have not been implemented for this transfer.",
                ));
            }
            let object = p.str("to_reporter")?;
            if !(parent.pps.iter()).any(|x| x.name == object && x.reporter.is_some()) {
                return Err(p.err("to_reporter", "This object must be a Reporter object."));
            }
            Box::new(kinds::Cloned {
                from: reporters(p, "from_reporters")?,
                object,
                prefix: match p.is_set("prefix") {
                    true => p.str("prefix")?,
                    false => p.name.clone(),
                },
            })
        }
        c if c.starts_with("MultiAppGeneralField") => Box::new(general_exchange(p, e, parent)?),
        _ => Box::new(plain(p, e)?),
    })
}
