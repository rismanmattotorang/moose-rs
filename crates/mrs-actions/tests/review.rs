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
            "[k]\ntype=BodyForce\nvariable=u\nimplicit=false\n[]",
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
        (
            "Postprocessors",
            "[p]\ntype=ElementAverageValue\nvariable=u\nforce_preaux=true\n[]",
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
    assert_eq!((steps(true), steps(false)), (5, 1));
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
