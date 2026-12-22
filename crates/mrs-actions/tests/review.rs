//! Regression tests for defects that an independent review found and the upstream specs miss.

use mrs_actions::Options;
use mrs_core::ErrorKind;
use mrs_exec::Problem;
use std::path::Path;

/// Runs an input made of the common blocks and `rest`.
fn run(rest: &str) -> mrs_core::Result<Problem> {
    let mesh = if rest.contains("[Mesh]") {
        ""
    } else {
        "[Mesh]\ntype=GeneratedMesh\ndim=1\nnx=2\n[]\n"
    };
    let text = format!("{mesh}[Variables]\n[u]\n[]\n[]\n{rest}");
    let mut root = mrs_hit::parse("test.i", &text)?;
    let used = mrs_hit::expand(&mut root)?.used;
    let (mut p, e) = mrs_actions::build(&root, Path::new("test.i"), &Options::default(), &used)?;
    p.console = false;
    p.run(&e)?;
    Ok(p)
}

fn pp(p: &Problem, name: &str) -> f64 {
    let i = p.pps.iter().position(|q| q.name == name);
    p.fields.pps[i.expect("postprocessor")]
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9, "{a} is not {b}");
}

const STEADY: &str = "[Executioner]\ntype=Steady\n[]\n";
const REACTION: &str = "[Kernels]\n[r]\ntype=Reaction\nvariable=u\n[]\n[c]\ntype=CoupledForce\nvariable=u\nv=a\n[]\n[]\n\
     [AuxVariables]\n[a]\n[]\n[z]\n[]\n[]\n";

#[test]
fn postprocessor_read_by_an_aux_kernel_runs_first() {
    let p = run(&format!(
        "{REACTION}{STEADY}
        [AuxKernels]\n[a]\ntype=NormalizationAux\nvariable=a\nsource_variable=z\nshift=p\nexecute_on=LINEAR\n[]\n[]
        [Postprocessors]\n[p]\ntype=FunctionValuePostprocessor\nfunction='-7'\nexecute_on=LINEAR\n[]
        [u]\ntype=ElementAverageValue\nvariable=u\n[]\n[]"
    ));
    close(pp(&p.unwrap(), "u"), 7.0);
}

#[test]
fn nonlinear_objects_run_during_the_iteration() {
    let p = run(&format!(
        "{REACTION}{STEADY}
        [AuxKernels]\n[a]\ntype=ConstantAux\nvariable=a\nvalue=5\nexecute_on=NONLINEAR\n[]\n[]
        [BCs]\n[]
        [ICs]\n[u]\ntype=ConstantIC\nvariable=u\nvalue=1\n[]\n[]
        [Postprocessors]\n[u]\ntype=ElementAverageValue\nvariable=u\n[]\n[]"
    ));
    close(pp(&p.unwrap(), "u"), 5.0);
}

#[test]
fn parameters_that_change_results_are_refused() {
    for (block, line) in [
        (
            "Kernels",
            "[k]\ntype=TimeDerivative\nvariable=u\nimplicit=false\n[]",
        ),
        (
            "Materials",
            "[m]\ntype=GenericConstantMaterial\nprop_names=p\nprop_values=1\nconstant_on=ELEMENT\n[]",
        ),
        (
            "Materials",
            "[m]\ntype=GenericConstantMaterial\nprop_names=p\nprop_values=1\ncompute=false\n[]",
        ),
        (
            "Postprocessors",
            "[p]\ntype=NumElements\nelem_filter=total\n[]",
        ),
    ] {
        let e = run(&format!(
            "[Problem]\nsolve=false\n[]\n{STEADY}[{block}]\n{line}\n[]"
        ));
        let e = e.err().unwrap_or_else(|| panic!("accepted: {line}"));
        assert_eq!(e.kind, ErrorKind::NotPorted, "{line}: {e}");
    }
}

#[test]
fn function_dt_lands_on_the_knots() {
    let p = run(
        "[Kernels]\n[t]\ntype=TimeDerivative\nvariable=u\n[]\n[]
        [Functions]\n[f]\ntype=PiecewiseConstant\nx='0 1 2'\ny='0.7 0.5 0.5'\n[]\n[]
        [Executioner]\ntype=Transient\nnum_steps=2\n[TimeStepper]\ntype=FunctionDT\nfunction=f\n[]\n[]",
    );
    close(p.unwrap().fields.t, 1.0);
}

#[test]
fn element_postprocessors() {
    let p = run(&format!(
        "[Mesh]\n[g]\ntype=CartesianMeshGenerator\ndim=1\ndx='1 3'\nsubdomain_id='0 1'\n[]\n[]
        [Problem]\nsolve=false\n[]\n{STEADY}
        [Postprocessors]\n[h]\ntype=AverageElementSize\nblock=1\n[]\n[]"
    ));
    close(pp(&p.unwrap(), "h"), 3.0);
    let p = run(&format!(
        "[Mesh]\ntype=GeneratedMesh\ndim=2\ncoord_type=RZ\n[]
        [ICs]\n[u]\ntype=FunctionIC\nvariable=u\nfunction=x\n[]\n[]
        [Problem]\nsolve=false\n[]\n{STEADY}
        [Postprocessors]\n[e]\ntype=ElementalVariableValue\nvariable=u\nelementid=0\n[]\n[]"
    ));
    close(pp(&p.unwrap(), "e"), 0.5);
}

#[test]
fn steady_state_norm_without_the_step_size() {
    // du/dt = 1 with dt = 1e-3: the relative change is large per unit of time, small per step
    let steps = |by_dt: bool| {
        let p = run(&format!(
            "[ICs]\n[u]\ntype=ConstantIC\nvariable=u\nvalue=100\n[]\n[]
            [Kernels]\n[t]\ntype=TimeDerivative\nvariable=u\n[]\n[f]\ntype=BodyForce\nvariable=u\n[]\n[]
            [Executioner]\ntype=Transient\ndt=1e-3\nnum_steps=5\nsteady_state_detection=true
            steady_state_tolerance=1e-4\nnormalize_solution_diff_norm_by_dt={by_dt}\n[]"
        ));
        p.unwrap().fields.step
    };
    // the counter goes one step further at the end, as upstream
    assert_eq!((steps(true), steps(false)), (6, 2));
}

#[test]
fn small_update_ends_the_iteration() {
    // u^2 = 4 from u = 1
    let its = |tol: &str| {
        let p = run(&format!(
            "[ICs]\n[u]\ntype=ConstantIC\nvariable=u\nvalue=1\n[]\n[]
            [Kernels]\n[d]\ntype=ADMatReaction\nvariable=u\nreaction_rate=k\n[]
            [b]\ntype=BodyForce\nvariable=u\nvalue=4\n[]\n[]
            [Materials]\n[k]\ntype=ADParsedMaterial\nproperty_name=k\ncoupled_variables=u\nexpression='-u'\n[]\n[]
            [Postprocessors]\n[n]\ntype=NumNonlinearIterations\n[]\n[]
            [Executioner]\ntype=Steady\nnl_rel_step_tol={tol}\n[]"
        ));
        pp(&p.unwrap(), "n")
    };
    assert!(its("0.5") < its("0"));
}

#[test]
fn parameters_follow_the_declarations_of_moose() {
    let err = |block: &str| run(&format!("[Problem]\nsolve=false\n[]\n{STEADY}{block}")).err();
    // required by MOOSE for this class only
    let e = err("[BCs]\n[b]\ntype=DirichletBC\nvariable=u\nvalue=1\n[]\n[]").unwrap();
    assert!(
        e.message
            .contains("missing required parameter 'BCs/b/boundary'"),
        "{e}"
    );
    // does not exist for this class, though its base has it here
    let e =
        err("[Postprocessors]\n[p]\ntype=ElementAverageValue\nvariable=u\nboundary=left\n[]\n[]");
    assert!(e.unwrap().message.contains("unused parameter"));
    // exists in MOOSE only
    let e = err(
        "[Kernels]\n[k]\ntype=Diffusion\nvariable=u\nsearch_method=nearest_node_connected_sides\n[]\n[]",
    );
    assert_eq!(e.unwrap().kind, ErrorKind::NotPorted);
}

const SQUARE: &str = "[Mesh]\ntype=GeneratedMesh\ndim=2\nnx=6\nny=6\n[]\n";

#[test]
fn a_multiplier_holds_the_average() {
    // the constraint of `AverageValueConstraint` with the multiplier in the field equation
    let input = format!(
        "{SQUARE}[Variables]\n[l]\nfamily=SCALAR\n[]\n[]
        [Kernels]\n[d]\ntype=Diffusion\nvariable=u\n[]\n[f]\ntype=BodyForce\nvariable=u\nfunction='x-0.5'\n[]
        [m]\ntype=ScalarLagrangeMultiplier\nvariable=u\nlambda=l\n[]\n[]
        [ScalarKernels]\n[c]\ntype=AverageValueConstraint\nvariable=l\npp_name=i\nvalue=2.5\n[]\n[]
        [Postprocessors]\n[i]\ntype=ElementIntegralVariablePostprocessor\nvariable=u\nexecute_on=LINEAR\n[]
        [a]\ntype=ElementAverageValue\nvariable=u\n[]\n[]{STEADY}"
    );
    let p = run(&input).unwrap();
    close(pp(&p, "a"), 2.5);
}

#[test]
fn row_scaling_does_not_change_the_solution() {
    let solve = |scaling: &str| {
        let p = run(&format!(
            "[Variables]\n[u]\n{scaling}[]\n[]
            [Kernels]\n[d]\ntype=Diffusion\nvariable=u\n[]\n[r]\ntype=Reaction\nvariable=u\n[]\n[]
            [BCs]\n[l]\ntype=DirichletBC\nvariable=u\nboundary=left\nvalue=1\n[]\n[]{STEADY}"
        ));
        p.unwrap()
    };
    let (a, b) = (solve(""), solve("scaling=1e-6\n"));
    for (x, y) in a.fields.u.iter().zip(&b.fields.u) {
        close(*x, *y);
    }
    // the residual of the first iterate is dominated by the unscaled boundary row or scaled rows
    assert!(b.history[0] < a.history[0]);
}

#[test]
fn periodic_boundaries_carry_the_same_values() {
    let p = run(&format!(
        "{SQUARE}[Kernels]\n[d]\ntype=Diffusion\nvariable=u\n[]\n[r]\ntype=Reaction\nvariable=u\n[]
        [f]\ntype=BodyForce\nvariable=u\nfunction='x*x+y'\n[]\n[]
        [BCs]\n[Periodic]\n[all]\nvariable=u\nauto_direction='x y'\n[]\n[]\n[]
        [Postprocessors]\n[l]\ntype=SideAverageValue\nvariable=u\nboundary=left\n[]
        [r]\ntype=SideAverageValue\nvariable=u\nboundary=right\n[]
        [a]\ntype=ElementAverageValue\nvariable=u\n[]\n[]{STEADY}"
    ))
    .unwrap();
    close(pp(&p, "l"), pp(&p, "r"));
    // without flux through the boundary the average is that of the source
    close(pp(&p, "a"), 1.0 / 3.0 + 0.5);
    assert_eq!(p.fields.u.len(), 36);
}

#[test]
fn functions_read_scalar_variables() {
    let p = run(&format!(
        "[AuxVariables]\n[s]\nfamily=SCALAR\ninitial_condition=4\n[]\n[]
        [Functions]\n[f]\ntype=ParsedFunction\nexpression='a*2'\nsymbol_names=a\nsymbol_values=s\n[]\n[]
        [Kernels]\n[r]\ntype=Reaction\nvariable=u\n[]\n[f]\ntype=BodyForce\nvariable=u\nfunction=f\n[]\n[]
        [Postprocessors]\n[a]\ntype=ElementAverageValue\nvariable=u\n[]\n[]{STEADY}"
    ))
    .unwrap();
    close(pp(&p, "a"), 8.0);
}

#[test]
fn postprocessors_remember_earlier_steps() {
    let p = run(&format!(
        "{SQUARE}[Kernels]\n[t]\ntype=TimeDerivative\nvariable=u\n[]\n[]
        [Postprocessors]
        [g]\ntype=TestPostprocessor\ntest_type=grow\nexecute_on='INITIAL TIMESTEP_END'\n[]
        [change]\ntype=ChangeOverTimePostprocessor\npostprocessor=g\n[]
        [total]\ntype=ChangeOverTimePostprocessor\npostprocessor=g\nchange_with_respect_to_initial=true
        execute_on='INITIAL TIMESTEP_END'\n[]
        [most]\ntype=TimeExtremeValue\npostprocessor=g\n[]
        [when]\ntype=TimeExtremeValue\npostprocessor=g\noutput_type=time\n[]
        [sum]\ntype=LinearCombinationPostprocessor\npp_names='g most'\npp_coefs='2 -1'\nb=3\n[]\n[]
        [Executioner]\ntype=Transient\nnum_steps=4\ndt=0.5\n[]"
    ))
    .unwrap();
    for (name, value) in [
        ("g", 5.0),
        ("change", 1.0),
        ("total", 4.0),
        ("most", 5.0),
        ("when", 2.0),
        ("sum", 8.0),
    ] {
        close(pp(&p, name), value);
    }
}

#[test]
fn lumped_mass_keeps_the_total() {
    // u' = -u from a constant state: both masses give u0 / (1 + dt)
    let p = run(&format!(
        "{SQUARE}[Kernels]\n[t]\ntype=MassLumpedTimeDerivative\nvariable=u\n[]
        [r]\ntype=Reaction\nvariable=u\n[]\n[]
        [ICs]\n[i]\ntype=ConstantIC\nvariable=u\nvalue=3\n[]\n[]
        [Postprocessors]\n[a]\ntype=ElementAverageValue\nvariable=u\n[]\n[]
        [Executioner]\ntype=Transient\nnum_steps=1\ndt=0.5\n[]"
    ))
    .unwrap();
    close(pp(&p, "a"), 2.0);
}

#[test]
fn a_postprocessor_stays_on_the_blocks_of_its_variable() {
    let input = "[Mesh]\n[g]\ntype=GeneratedMeshGenerator\ndim=1\nnx=4\n[]
        [b]\ntype=SubdomainBoundingBoxGenerator\ninput=g\nblock_id=1\nbottom_left='0 0 0'\ntop_right='0.5 0 0'\n[]\n[]
        [AuxVariables]\n[v]\nblock=1\ninitial_condition=2\n[]\n[]
        [Variables]\n[u]\n[]\n[]
        [Kernels]\n[r]\ntype=Reaction\nvariable=u\n[]\n[]
        [Postprocessors]\n[a]\ntype=ElementAverageValue\nvariable=v\nBLOCK[]\n[]
        [Executioner]\ntype=Steady\n[]";
    let e = run(&input.replace("BLOCK", "")).err().unwrap();
    assert!(e.to_string().contains("must be a subset"), "{e}");
    close(
        pp(&run(&input.replace("BLOCK", "block=1\n")).unwrap(), "a"),
        2.0,
    );
}

#[test]
fn saved_and_tagged_contributions_balance() {
    // the flux of u = x is 1 on both sides, and a kernel gives nothing in total
    let p = run(&format!(
        "{SQUARE}[Problem]\nextra_tag_vectors=flow\nextra_tag_matrices=mass\n[]
        [AuxVariables]\n[saved]\n[]\n[tagged]\n[]\n[diagonal]\n[]\n[]
        [Kernels]\n[d]\ntype=Diffusion\nvariable=u\nsave_in=saved\nextra_vector_tags=flow\n[]
        [m]\ntype=MassMatrix\nvariable=u\nmatrix_tags=mass\n[]\n[]
        [AuxKernels]\n[t]\ntype=TagVectorAux\nvariable=tagged\nv=u\nvector_tag=flow\n[]
        [m]\ntype=TagMatrixAux\nvariable=diagonal\nv=u\nmatrix_tag=mass\n[]\n[]
        [BCs]\n[l]\ntype=DirichletBC\nvariable=u\nboundary=left\nvalue=0\n[]
        [r]\ntype=DirichletBC\nvariable=u\nboundary=right\nvalue=1\n[]\n[]
        [Postprocessors]\n[all]\ntype=NodalSum\nvariable=saved\n[]
        [saved]\ntype=NodalSum\nvariable=saved\nboundary=right\n[]
        [tagged]\ntype=NodalSum\nvariable=tagged\nboundary=left\n[]
        [mass]\ntype=NodalSum\nvariable=diagonal\n[]\n[]
        [Executioner]\ntype=Steady\n[]"
    ))
    .unwrap();
    close(pp(&p, "all"), 0.0);
    close(pp(&p, "saved"), 1.0);
    close(pp(&p, "tagged"), -1.0);
    // the integral of the square of a bilinear shape function is a ninth of its cell
    close(pp(&p, "mass"), 4.0 / 9.0);
}

#[test]
fn a_reference_residual_ends_the_iteration() {
    let input = |more: &str| {
        format!(
            "{SQUARE}[Problem]\nextra_tag_vectors=ref\n[]
            [Kernels]\n[r]\ntype=PReaction\nvariable=u\npower=3\nabsolute_value_vector_tags=ref\n[]
            [f]\ntype=BodyForce\nvariable=u\nvalue=8\nabsolute_value_vector_tags=ref\n[]\n[]
            [ICs]\n[i]\ntype=ConstantIC\nvariable=u\nvalue=3\n[]\n[]
            [Convergence]\n[c]\ntype=ReferenceResidualConvergence\nreference_vector=ref
            nl_abs_tol=1e-50\n{more}\n[]\n[]
            [Postprocessors]\n[n]\ntype=NumNonlinearIterations\n[]\n[]
            [Executioner]\ntype=Steady\nnonlinear_convergence=c\n[]"
        )
    };
    let count = |rel: &str| pp(&run(&input(&format!("nl_rel_tol={rel}"))).unwrap(), "n");
    // (u^3 - 8) / (u^3 + 8) is 0.54 at the start, 0.20 and 0.027 after one and two steps
    assert_eq!([count("0.6"), count("0.3"), count("0.05")], [0.0, 1.0, 2.0]);
    let e = run(&input("group_variables='u w'")).err().unwrap();
    assert!(e.to_string().contains("'w' is not a variable"), "{e}");
}

#[test]
fn kernels_at_nodes_follow_their_equation() {
    // du/dt + 2 u = 6 from 0 with the implicit Euler method: 3 - 3 / (1 + 2 dt)^n
    let p = run(
        "[NodalKernels]\n[t]\ntype=TimeDerivativeNodalKernel\nvariable=u\n[]
        [r]\ntype=ReactionNodalKernel\nvariable=u\ncoeff=2\n[]
        [c]\ntype=ConstantRate\nvariable=u\nrate=6\n[]\n[]
        [Postprocessors]\n[u]\ntype=ElementAverageValue\nvariable=u\n[]
        [n]\ntype=NumNonlinearIterations\n[]\n[]
        [Executioner]\ntype=Transient\nnum_steps=2\ndt=0.5\nsolve_type=NEWTON\n[]",
    )
    .unwrap();
    close(pp(&p, "u"), 3.0 - 3.0 / 4.0);
    // the Jacobian is exact, so that a linear equation needs one iteration
    close(pp(&p, "n"), 1.0);
}

const FUNCTORS: &str = "[Mesh]\n[g]\ntype=GeneratedMeshGenerator\ndim=1\nnx=4\n[]
    [b]\ntype=SubdomainBoundingBoxGenerator\ninput=g\nblock_id=1\nbottom_left='0 0 0'\ntop_right='0.5 0 0'\n[]\n[]
    [Kernels]\n[r]\ntype=Reaction\nvariable=u\n[]\n[]
    [Executioner]\ntype=Steady\n[]\n";

#[test]
fn functors_are_built_in_the_order_of_their_use() {
    // `twice` reads `part`, which comes later and differs from block to block
    let p = run(&format!(
        "{FUNCTORS}[FunctorMaterials]
        [a]\ntype=ParsedFunctorMaterial\nproperty_name=twice\nexpression='2*p + x'\nfunctor_names=part\nfunctor_symbols=p\n[]
        [b]\ntype=GenericFunctorMaterial\nprop_names=part\nprop_values=1\nblock=0\n[]
        [c]\ntype=GenericFunctorMaterial\nprop_names=part\nprop_values=n\nblock=1\n[]\n[]
        [Postprocessors]\n[n]\ntype=NumElements\nexecute_on='INITIAL TIMESTEP_END'\n[]
        [i]\ntype=ElementIntegralFunctorPostprocessor\nfunctor=twice\n[]\n[]"
    ))
    .unwrap();
    // the halves give 2 * 4 / 2 and 2 * 1 / 2, and x gives 1 / 2
    close(pp(&p, "i"), 5.5);
}

#[test]
fn functors_with_gaps_and_cycles_are_refused() {
    let fails = |materials: &str, name: &str| {
        let input = format!(
            "{FUNCTORS}[FunctorMaterials]\n{materials}\n[]
            [Postprocessors]\n[i]\ntype=ElementIntegralFunctorPostprocessor\nfunctor={name}\n[]\n[]"
        );
        run(&input).err().expect("an error").to_string()
    };
    let part = "[a]\ntype=GenericFunctorMaterial\nprop_names=f\nprop_values=1\nblock=0\n[]\n";
    let e = fails(part, "f");
    assert!(e.contains("provided subdomain"), "{e}");
    // the gap shows through a functor that reads it
    let through = "[b]\ntype=GenericFunctorMaterial\nprop_names=g\nprop_values=f\n[]";
    let e = fails(&format!("{part}{through}"), "g");
    assert!(e.contains("provided subdomain"), "{e}");
    let twice = "[b]\ntype=GenericFunctorMaterial\nprop_names=f\nprop_values=2\n[]";
    let e = fails(&format!("{part}{twice}"), "f");
    assert!(e.contains("defined twice"), "{e}");
    let round = "[a]\ntype=GenericFunctorMaterial\nprop_names=f\nprop_values=g\n[]\n\
         [b]\ntype=GenericFunctorMaterial\nprop_names=g\nprop_values=f\n[]";
    let e = fails(round, "f");
    assert!(e.to_lowercase().contains("cycl"), "{e}");
}

/// Integral of the number `id` over a mesh made by `[Mesh]`.
fn numbered(mesh: &str) -> mrs_core::Result<f64> {
    let p = run(&format!(
        "[Mesh]\n[g]\ntype=GeneratedMeshGenerator\ndim=1\nnx=4\n[]
        [i]\ntype=ParsedExtraElementIDGenerator\ninput=g\nextra_elem_integer_name=id\nexpression='if(x<0.5,1,5)'\n[]\n{mesh}\n[]
        [Kernels]\n[r]\ntype=Reaction\nvariable=u\n[]\n[]
        [AuxVariables]\n[a]\nfamily=MONOMIAL\norder=CONSTANT\n[]\n[]
        [AuxKernels]\n[a]\ntype=ExtraElementIDAux\nvariable=a\nextra_id_name=id\n[]\n[]
        [Postprocessors]\n[a]\ntype=ElementIntegralVariablePostprocessor\nvariable=a\n[]\n[]
        [Executioner]\ntype=Steady\n[]"
    ))?;
    Ok(pp(&p, "a"))
}

#[test]
fn numbers_of_elements_follow_changes_of_the_mesh() {
    close(numbered("").unwrap(), 3.0);
    close(numbered("uniform_refine=2").unwrap(), 3.0);
    // two layers of one half each; the upper one has 9 in place of 5
    let extrude = "[e]\ntype=AdvancedExtruderGenerator\ninput=i\ndirection='0 1 0'\nheights='0.5 0.5'\nnum_layers='1 2'\n\
         elem_integer_names_to_swap=id\nelem_integers_swaps='1 1;\n5 9'\n[]";
    close(numbered(extrude).unwrap(), 4.0);
    // without the first quarter
    let delete = "[b]\ntype=SubdomainBoundingBoxGenerator\ninput=i\nblock_id=1\nbottom_left='0 0 0'\ntop_right='0.25 0 0'\n[]
        [d]\ntype=BlockDeletionGenerator\ninput=b\nblock=1\n[]";
    close(numbered(delete).unwrap(), 2.75);
    // a mesh without numbers joins: its elements have none, which shows as -1
    let join = "[h]\ntype=GeneratedMeshGenerator\ndim=1\nxmin=2\nxmax=3\n[]
        [c]\ntype=CombinerGenerator\ninputs='h i'\n[]";
    close(numbered(join).unwrap(), 2.0);
}

#[test]
fn combinations_of_numbers_get_a_number() {
    // (1, 0), (1, 1), (5, 2) and (5, 3) become 0, 1, 2 and 3
    let planes = "[p]\ntype=PlaneIDMeshGenerator\ninput=i\nplane_axis=x\nplane_coordinates='0 0.25 0.5 0.75 1'\nid_name=plane\n[]";
    let unique = |rest: &str| {
        let input = format!(
            "{planes}\n[q]\ntype=UniqueExtraIDMeshGenerator\ninput=p\nid_name='id plane'\nnew_id_name=id\n{rest}\n[]"
        );
        numbered(&input)
    };
    close(unique("").unwrap(), 6.0 / 4.0);
    // 10 * id + plane
    close(unique("new_id_rule='10 1'").unwrap(), 30.0 + 1.5);
    let e = unique("new_id_rule='10'").err().unwrap().to_string();
    assert!(e.contains("length equal"), "{e}");
    let missing = "[q]\ntype=SubdomainBoundingBoxGenerator\ninput=i\nblock_id=1\ninteger_name=no\nbottom_left='0 0 0'\ntop_right='1 0 0'\n[]";
    let e = numbered(missing).err().unwrap().to_string();
    assert!(e.contains("does not have an element integer"), "{e}");
}
