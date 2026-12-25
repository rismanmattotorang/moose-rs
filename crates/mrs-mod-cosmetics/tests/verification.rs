//! The objects of the module against analytic solutions, through the whole solver.
//!
//! `cargo test -p mrs-mod-cosmetics --test verification -- --nocapture` prints the measured
//! errors that `docs/COSMETICS.md` quotes.

use mrs_actions::Options;
use mrs_exec::Problem;
use mrs_mod_cosmetics::potts_guy_permeability;
use std::path::Path;

fn run(text: &str) -> Problem {
    let mut root = mrs_hit::parse("test.i", text).expect("input");
    let used = mrs_hit::expand(&mut root).expect("expansion").used;
    let (mut p, e) = mrs_actions::build(&root, Path::new("test.i"), &Options::default(), &used)
        .unwrap_or_else(|e| panic!("{e}"));
    p.console = false;
    p.run(&e).unwrap_or_else(|e| panic!("{e}"));
    p
}

fn pp(p: &Problem, name: &str) -> f64 {
    let i = p.pps.iter().position(|q| q.name == name);
    p.fields.pps[i.unwrap_or_else(|| panic!("no postprocessor {name}"))]
}

/// Two layers, 40 and 60 micrometres, between `u = 2` and `u = 0`. The scaled concentration is
/// linear in each layer and continuous; the concentration jumps by the ratio of the partition
/// coefficients.
#[test]
fn two_layers_with_a_partition_jump() {
    let p = run("
[Mesh]
  [line]
    type = GeneratedMeshGenerator
    dim = 1
    nx = 10
    xmax = 1e-4
  []
  [upper]
    type = SubdomainBoundingBoxGenerator
    input = line
    bottom_left = '0 -1 -1'
    top_right = '4e-5 1 1'
    block_id = 1
  []
[]
[Variables]
  [u]
  []
[]
[AuxVariables]
  [c]
    order = CONSTANT
    family = MONOMIAL
  []
[]
[Kernels]
  [diffusion]
    type = PartitionedDiffusion
    variable = u
  []
[]
[AuxKernels]
  [c]
    type = ConcentrationAux
    variable = c
    scaled = u
  []
[]
[BCs]
  [donor]
    type = DirichletBC
    variable = u
    boundary = left
    value = 2
  []
  [sink]
    type = DirichletBC
    variable = u
    boundary = right
    value = 0
  []
[]
[Materials]
  [upper]
    type = GenericConstantMaterial
    block = 1
    prop_names = 'diffusivity partition_coefficient'
    prop_values = '1e-13 5'
  []
  [lower]
    type = GenericConstantMaterial
    block = 0
    prop_names = 'diffusivity partition_coefficient'
    prop_values = '1e-11 0.8'
  []
[]
[Postprocessors]
  [flux]
    type = PermeationFlux
    variable = u
    boundary = right
  []
  [interface]
    type = PointValue
    variable = u
    point = '4e-5 0 0'
  []
  [c_upper]
    type = ElementAverageValue
    variable = c
    block = 1
  []
  [c_lower]
    type = ElementAverageValue
    variable = c
    block = 0
  []
  [mass_upper]
    type = LayerMass
    variable = u
    block = 1
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-13
[]
");
    let (r1, r2) = (4e-5 / (5.0 * 1e-13), 6e-5 / (0.8 * 1e-11));
    let flux = 2.0 / (r1 + r2);
    let at = 2.0 - flux * r1;
    let rel = |name: &str, exact: f64| {
        let e = (pp(&p, name) / exact - 1.0).abs();
        println!(
            "two layers: {name} = {:e}, exact {exact:e}, relative error {e:.3e}",
            pp(&p, name)
        );
        e
    };
    assert!(rel("flux", flux) < 1e-9);
    assert!(rel("interface", at) < 1e-9);
    // the concentration on the two sides of the interface is 5 u and 0.8 u
    assert!(rel("c_upper", 5.0 * (2.0 + at) / 2.0) < 1e-9);
    assert!(rel("c_lower", 0.8 * at / 2.0) < 1e-9);
    assert!(rel("mass_upper", 5.0 * (2.0 + at) / 2.0 * 4e-5) < 1e-9);
}

/// A membrane that starts empty, with a constant donor and a perfect sink. The cumulative
/// amount approaches `F (t - L^2 / (6 D))`.
fn membrane(n: usize, dt: f64) -> (f64, f64) {
    let p = run(&format!(
        "
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = {n}
  xmax = 2e-5
[]
[Variables]
  [u]
  []
[]
[Kernels]
  [storage]
    type = PartitionedTimeDerivative
    variable = u
    partition_coefficient = 3
  []
  [diffusion]
    type = PartitionedDiffusion
    variable = u
    partition_coefficient = 3
    diffusivity = 1e-13
  []
[]
[BCs]
  [donor]
    type = DirichletBC
    variable = u
    boundary = left
    value = 1
  []
  [sink]
    type = DirichletBC
    variable = u
    boundary = right
    value = 0
  []
[]
[Postprocessors]
  [flux]
    type = PermeationFlux
    variable = u
    boundary = right
    partition_coefficient = 3
    diffusivity = 1e-13
  []
  [amount]
    type = CumulativePermeation
    flux = flux
  []
  [lag]
    type = PermeationLagTime
    flux = flux
    cumulative = amount
  []
[]
[Executioner]
  type = Transient
  solve_type = NEWTON
  dt = {dt}
  end_time = 8000
  nl_rel_tol = 1e-12
[]
"
    ));
    (pp(&p, "lag"), pp(&p, "flux"))
}

#[test]
fn lag_time_of_a_membrane() {
    let exact = 2e-5f64.powi(2) / (6.0 * 1e-13);
    let steady = 3.0 * 1e-13 / 2e-5;
    let mut errors = Vec::new();
    for (n, dt) in [(25, 40.0), (50, 20.0), (100, 10.0)] {
        let (lag, flux) = membrane(n, dt);
        let error = (lag / exact - 1.0).abs();
        println!(
            "lag time n={n} dt={dt}: {lag:.3} s, exact {exact:.3} s, relative error {error:.3e}; flux {flux:.6e}, steady {steady:.6e}"
        );
        assert!((flux / steady - 1.0).abs() < 1e-4);
        errors.push(error);
    }
    assert!(errors[1] < 0.03, "{}", errors[1]);
    assert!(errors[2] < errors[1] && errors[1] < errors[0]);
}

/// A dose in a film on three layers; the dermis clears the active. `film` adds the lines that
/// make the film dry.
fn dose(thickness: &str, extra: &str, steps: usize) -> Problem {
    run(&dose_text(thickness, extra, steps, ""))
}

/// The input of [`dose`]; `more` adds lines to `[Postprocessors]`.
fn dose_text(thickness: &str, extra: &str, steps: usize, more: &str) -> String {
    format!(
        "
[GlobalParams]
  film_thickness = {thickness}
  mass_transfer_coefficient = 1e-6
  {extra}
[]
[Mesh]
  [line]
    type = GeneratedMeshGenerator
    dim = 1
    nx = 220
    xmax = 1.1e-3
  []
  [corneum]
    type = SubdomainBoundingBoxGenerator
    input = line
    bottom_left = '0 -1 -1'
    top_right = '1.5e-5 1 1'
    block_id = 1
  []
  [epidermis]
    type = SubdomainBoundingBoxGenerator
    input = corneum
    bottom_left = '1.5e-5 -1 -1'
    top_right = '1e-4 1 1'
    block_id = 2
  []
[]
[Functions]
  [drying]
    type = DryingFilmThickness
    initial_thickness = 1e-5
    evaporation_flux = 1e-5
    solvent_density = 1000
    nonvolatile_fraction = 0.2
  []
[]
[Variables]
  [u]
  []
[]
[Kernels]
  [storage]
    type = PartitionedTimeDerivative
    variable = u
  []
  [diffusion]
    type = PartitionedDiffusion
    variable = u
  []
  [clearance]
    type = ClearanceSink
    variable = u
    block = 0
    clearance_rate = 1e-3
  []
[]
[BCs]
  [dose]
    type = FiniteDoseBC
    variable = u
    boundary = left
    vehicle_amount = film
  []
[]
[Materials]
  [corneum]
    type = GenericConstantMaterial
    block = 1
    prop_names = 'diffusivity partition_coefficient'
    prop_values = '5e-14 4'
  []
  [epidermis]
    type = GenericConstantMaterial
    block = 2
    prop_names = 'diffusivity partition_coefficient'
    prop_values = '1e-10 1.2'
  []
  [dermis]
    type = GenericConstantMaterial
    block = 0
    prop_names = 'diffusivity partition_coefficient'
    prop_values = '2e-10 1'
  []
[]
[Postprocessors]
  [film]
    type = VehicleFilmAmount
    variable = u
    boundary = left
    initial_amount = 2e-4
  []
  [corneum]
    type = LayerMass
    variable = u
    block = 1
  []
  [epidermis]
    type = LayerMass
    variable = u
    block = 2
  []
  [dermis]
    type = LayerMass
    variable = u
    block = 0
  []
  [rate]
    type = ClearanceRate
    variable = u
    block = 0
    clearance_rate = 1e-3
  []
  [cleared]
    type = CumulativePermeation
    flux = rate
  []
  [surface]
    type = PointValue
    variable = u
    point = '0 0 0'
  []
  {more}
[]
[Executioner]
  type = Transient
  solve_type = NEWTON
  dt = 60
  num_steps = {steps}
  nl_rel_tol = 1e-13
[]
"
    )
}

fn balance(p: &Problem, what: &str) -> f64 {
    let parts = ["film", "corneum", "epidermis", "dermis", "cleared"].map(|n| pp(p, n));
    let total: f64 = parts.iter().sum();
    let error = (total / 2e-4 - 1.0).abs();
    println!(
        "{what}: film {:.6e} corneum {:.6e} epidermis {:.6e} dermis {:.6e} cleared {:.6e}; total {total:.12e} of 2e-4, relative error {error:.3e}",
        parts[0], parts[1], parts[2], parts[3], parts[4]
    );
    error
}

#[test]
fn finite_dose_conserves_the_amount() {
    for steps in [1, 10, 240] {
        let p = dose("1e-5", "", steps);
        assert!(balance(&p, &format!("finite dose, {steps} steps of 60 s")) < 1e-10);
        assert!(pp(&p, "film") < 2e-4 && pp(&p, "film") > 0.0);
        assert!(pp(&p, "corneum") > 0.0);
    }
    let p = dose("1e-5", "", 240);
    assert!(pp(&p, "cleared") > 0.0);
}

#[test]
fn drying_film_concentrates_and_conserves() {
    // The film dries from 10 to 2 micrometres in 800 s. With k_m = 1e-6 m/s it empties into the
    // skin in about h/k_m = 10 s, far inside one step of 60 s, so a solubility never binds here.
    let wet = dose("1e-5", "", 60);
    let dry = dose("drying", "", 60);
    assert!(balance(&dry, "drying film") < 1e-10);
    let (wet_left, dry_left) = (pp(&wet, "film"), pp(&dry, "film"));
    println!("film after 3600 s: constant {wet_left:e}, drying {dry_left:e}");
    // the more concentrated the film, the faster it is depleted
    assert!(dry_left < wet_left);

    // A cap that is above the film that is left changes nothing, to the last digit.
    let not_reached = dose("drying", "solubility = 50", 60);
    assert_eq!(pp(&not_reached, "film"), dry_left);

    // Regression: the first version judged saturation by the concentration at the start of the
    // step. With a = dt k_m / h = 6 the film of 20 per m^3 was above a solubility of 15 at the
    // start, the flux k_m (S - u) was not damped by 1 + a, and one step took more than the film
    // held: its amount became negative. A film that is empty after the step is not saturated.
    let low = dose("drying", "solubility = 15", 60);
    assert!(balance(&low, "drying film, low solubility") < 1e-10);
    assert!(
        pp(&low, "film") >= 0.0,
        "film amount {:e}",
        pp(&low, "film")
    );
    assert_eq!(pp(&low, "film"), dry_left);
}

#[test]
fn solubility_holds_back_a_thick_film() {
    // 1 mm of film: the step is a = 0.06 of the time scale h/k_m, the 2e-4 held per m^2 are
    // 0.2 per m^3 and a solubility of 0.1 binds for a long time. The flux is then k_m (S - u),
    // smaller than the k_m (C - u) of the unsaturated film, so more of the dose stays behind.
    let free = dose("1e-3", "", 60);
    let held = dose("1e-3", "solubility = 0.1", 60);
    assert!(balance(&free, "thick film") < 1e-10);
    assert!(balance(&held, "thick film with solubility") < 1e-10);
    let (a, b) = (pp(&free, "film"), pp(&held, "film"));
    println!("thick film after 3600 s: free {a:e}, with solubility {b:e}");
    assert!(b > a);
    assert!(pp(&held, "surface") <= 0.1 * (1.0 + 1e-9));
}

/// A membrane with the properties of `PottsGuyStratumCorneum` has the permeability of the
/// correlation: the steady flux from a donor of concentration one is `Kp`.
#[test]
fn potts_guy_material_gives_its_permeability() {
    // caffeine: 194.19 g/mol, log Kow -0.07
    let e = potts_guy_permeability(-0.07, 194.19, 0.5).expect("inside the domain");
    for (which, exact) in [("central", e.value.central), ("upper", e.value.upper)] {
        let p = run(&format!(
            "
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 5
  xmax = 1.5e-5
[]
[Variables]
  [u]
  []
[]
[Kernels]
  [diffusion]
    type = PartitionedDiffusion
    variable = u
  []
[]
[BCs]
  [donor]
    type = DirichletBC
    variable = u
    boundary = left
    value = 1
  []
  [sink]
    type = DirichletBC
    variable = u
    boundary = right
    value = 0
  []
[]
[Materials]
  [corneum]
    type = PottsGuyStratumCorneum
    log_kow = -0.07
    molecular_weight = 194.19
    log_uncertainty = 0.5
    estimate = {which}
    thickness = 1.5e-5
    partition_coefficient = 2
  []
[]
[Postprocessors]
  [flux]
    type = PermeationFlux
    variable = u
    boundary = right
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-13
[]
"
        ));
        let error = (pp(&p, "flux") / exact - 1.0).abs();
        println!(
            "potts-guy {which}: flux {:e} m/s, Kp {exact:e} m/s, relative error {error:.3e}",
            pp(&p, "flux")
        );
        assert!(error < 1e-9, "{error}");
    }
}

#[test]
fn an_estimate_without_an_interval_is_an_input_error() {
    let text = "
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 2
[]
[Variables]
  [u]
  []
[]
[Kernels]
  [diffusion]
    type = PartitionedDiffusion
    variable = u
  []
[]
[Materials]
  [corneum]
    type = PottsGuyStratumCorneum
    log_kow = 8
    molecular_weight = 194.19
    log_uncertainty = 0.5
    estimate = central
    thickness = 1.5e-5
    partition_coefficient = 2
  []
[]
[Executioner]
  type = Steady
[]
";
    let mut root = mrs_hit::parse("test.i", text).expect("input");
    let used = mrs_hit::expand(&mut root).expect("expansion").used;
    let made = mrs_actions::build(&root, Path::new("test.i"), &Options::default(), &used);
    let message = made.err().expect("outside the domain").to_string();
    assert!(message.contains("outside [-3, 6]"), "{message}");
}

/// The lag time of a dose that drains has no meaning; the run must stop with an error and not
/// write a (negative) number.
#[test]
fn lag_time_refuses_a_draining_dose() {
    let text = dose_text(
        "1e-5",
        "",
        240,
        "[flux_out]
    type = ClearanceRate
    variable = u
    block = 0
    clearance_rate = 1e-3
  []
  [lag]
    type = PermeationLagTime
    flux = flux_out
    cumulative = cleared
  []",
    );
    let mut root = mrs_hit::parse("test.i", &text).expect("input");
    let used = mrs_hit::expand(&mut root).expect("expansion").used;
    let (mut p, e) = mrs_actions::build(&root, Path::new("test.i"), &Options::default(), &used)
        .unwrap_or_else(|e| panic!("{e}"));
    p.console = false;
    let error = p
        .run(&e)
        .expect_err("a draining dose has no lag time")
        .to_string();
    assert!(error.contains("PermeationLagTime"), "{error}");
}
