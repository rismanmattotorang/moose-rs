//! The objects of the module against analytic solutions, through the whole solver.
//!
//! `cargo test -p mrs-mod-biophysics --test verification -- --nocapture` prints the measured
//! errors that `docs/BIOPHYSICS.md` quotes.

use mrs_actions::Options;
use mrs_exec::Problem;
use mrs_mod_biophysics::{BLOOD, GAS_CONSTANT, perfusion_coefficient, tissue};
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

/// A slab at 57 degrees Celsius on the left, insulated on the right, with perfusion and
/// metabolism: `T = T_a + Q/beta + theta_0 cosh((L - x)/l) / cosh(L/l)`, `l = sqrt(k/beta)`.
fn pennes(n: usize, second: bool) -> (f64, f64) {
    let l = (0.5f64 / 2500.0).sqrt();
    let (elem, order) = if second {
        ("EDGE3", "SECOND")
    } else {
        ("EDGE2", "FIRST")
    };
    let p = run(&format!(
        "
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = {n}
  xmax = 0.05
  elem_type = {elem}
[]
[Variables]
  [T]
    order = {order}
    initial_condition = 310.15
  []
[]
[Kernels]
  [conduction]
    type = ADHeatConduction
    variable = T
  []
  [perfusion]
    type = Perfusion
    variable = T
    perfusion = 2500
    arterial_temperature = 310.15
  []
  [metabolism]
    type = MetabolicHeatSource
    variable = T
    metabolic_heat = 1000
  []
[]
[BCs]
  [hot]
    type = DirichletBC
    variable = T
    boundary = left
    value = 330.15
  []
[]
[Materials]
  [tissue]
    type = GenericConstantMaterial
    prop_names = thermal_conductivity
    prop_values = 0.5
  []
[]
[Functions]
  [exact]
    type = ParsedFunction
    expression = '310.55 + 19.6*(exp((0.05-x)/{l})+exp(-(0.05-x)/{l}))/(exp(0.05/{l})+exp(-0.05/{l}))'
  []
[]
[Postprocessors]
  [error]
    type = ElementL2Error
    variable = T
    function = exact
  []
  [iterations]
    type = NumNonlinearIterations
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-12
[]
"
    ));
    (pp(&p, "error"), pp(&p, "iterations"))
}

#[test]
fn steady_pennes_converges_with_order_two() {
    for (second, theory) in [(false, 2.0), (true, 3.0)] {
        let sizes = [10, 20, 40, 80];
        let errors: Vec<(f64, f64)> = sizes.iter().map(|&n| pennes(n, second)).collect();
        for (k, (n, (e, its))) in sizes.iter().zip(&errors).enumerate() {
            let rate = match k {
                0 => f64::NAN,
                _ => (errors[k - 1].0 / e).log2(),
            };
            println!("pennes second={second} n={n} L2 error={e:.4e} order={rate:.3} newton={its}");
            // the problem is linear and the Jacobian exact: one Newton step
            assert!(*its <= 1.0, "{its} Newton steps");
            if k > 0 {
                assert!(
                    (rate - theory).abs() < 0.15,
                    "order {rate}, theory {theory}"
                );
            }
        }
    }
}

/// With no flux through the boundary, perfusion balances the sources at a uniform temperature.
#[test]
fn uniform_sources_balance_perfusion() {
    let p = run("
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 4
  ny = 4
[]
[Variables]
  [T]
    initial_condition = 300
  []
[]
[Kernels]
  [conduction]
    type = ADHeatConduction
    variable = T
    thermal_conductivity = 0.5
  []
  [perfusion]
    type = ADPerfusion
    variable = T
    perfusion = 2500
  []
  [metabolism]
    type = MetabolicHeatSource
    variable = T
    metabolic_heat = 1000
  []
  [sar]
    type = SARHeatSource
    variable = T
    sar = 2
    density = 1000
  []
  [field]
    type = ElectricFieldHeatSource
    variable = T
    electric_field = 100
    electrical_conductivity = 0.5
  []
[]
[Postprocessors]
  [low]
    type = NodalExtremeValue
    variable = T
    value_type = min
  []
  [high]
    type = NodalExtremeValue
    variable = T
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-12
[]
");
    // 310.15 + (1000 + 1000*2 + 0.5*0.5*100^2) / 2500
    let exact = 310.15 + 5500.0 / 2500.0;
    let worst = (pp(&p, "low") - exact)
        .abs()
        .max((pp(&p, "high") - exact).abs());
    println!(
        "uniform sources: T={} exact={exact} error={worst:.3e}",
        pp(&p, "high")
    );
    assert!(worst < 1e-9, "{worst}");
}

#[test]
fn tissue_table_reaches_the_solver() {
    let p = run("
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 4
[]
[Variables]
  [T]
    initial_condition = 300
  []
[]
[Kernels]
  [conduction]
    type = ADHeatConduction
    variable = T
  []
  [perfusion]
    type = Perfusion
    variable = T
  []
  [metabolism]
    type = MetabolicHeatSource
    variable = T
  []
[]
[Materials]
  [liver]
    type = TissueProperties
    tissue = liver
  []
[]
[Postprocessors]
  [T]
    type = ElementAverageValue
    variable = T
  []
  [k]
    type = ElementAverageMaterialProperty
    mat_prop = thermal_conductivity
  []
  [c]
    type = ElementAverageMaterialProperty
    mat_prop = specific_heat
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-12
[]
");
    let t = tissue("liver").expect("entry");
    let blood = BLOOD.density.mean * BLOOD.specific_heat.mean;
    let beta = perfusion_coefficient(t.heat_transfer_rate.mean, t.density.mean, blood);
    let exact = 310.15 + t.heat_generation_rate.mean * t.density.mean / beta;
    println!(
        "liver: beta={beta} W/(m^3 K), T={} exact={exact}",
        pp(&p, "T")
    );
    assert!((pp(&p, "T") - exact).abs() < 1e-9);
    // averages over the elements: equal up to the rounding of the sum
    assert!((pp(&p, "k") - 0.52).abs() < 1e-14 * 0.52);
    assert!((pp(&p, "c") - 3540.0).abs() < 1e-14 * 3540.0);
}

/// Tissue held at one temperature for `steps` steps of `dt` seconds.
fn held(temperature: f64, dt: f64, steps: usize) -> Problem {
    run(&format!(
        "
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 4
[]
[Variables]
  [T]
    initial_condition = {temperature}
  []
[]
[Kernels]
  [storage]
    type = TimeDerivative
    variable = T
  []
  [conduction]
    type = Diffusion
    variable = T
  []
[]
[BCs]
  [ends]
    type = DirichletBC
    variable = T
    boundary = 'left right'
    value = {temperature}
  []
[]
[Materials]
  [damage]
    type = ArrheniusDamage
    temperature = T
    frequency_factor = 3.1e98
    activation_energy = 6.28e5
  []
  [dose]
    type = ThermalDoseCEM43
    temperature = T
  []
  [perfusion]
    type = PerfusionShutdown
    baseline_perfusion = 2500
    threshold = 0.5
  []
[]
[Postprocessors]
  [omega]
    type = ElementAverageMaterialProperty
    mat_prop = damage_integral
  []
  [damaged]
    type = ElementAverageMaterialProperty
    mat_prop = damage_fraction
  []
  [alive]
    type = ElementAverageMaterialProperty
    mat_prop = survival_fraction
  []
  [cem43]
    type = ElementAverageMaterialProperty
    mat_prop = cem43
  []
  [perfusion]
    type = ElementAverageMaterialProperty
    mat_prop = perfusion
  []
  [volume]
    type = DamageVolume
  []
[]
[Executioner]
  type = Transient
  solve_type = NEWTON
  dt = {dt}
  num_steps = {steps}
[]
"
    ))
}

fn rate(temperature: f64) -> f64 {
    (3.1e98f64.ln() - 6.28e5 / (GAS_CONSTANT * temperature)).exp()
}

#[test]
fn arrhenius_at_constant_temperature() {
    // 60 degrees Celsius for 2 s
    let p = held(333.15, 0.1, 20);
    let exact = rate(333.15) * 2.0;
    let error = (pp(&p, "omega") / exact - 1.0).abs();
    println!(
        "arrhenius: Omega={} exact={exact} relative error={error:.3e}",
        pp(&p, "omega")
    );
    assert!(error < 1e-12, "{error}");
    assert!((pp(&p, "damaged") - (1.0 - (-exact).exp())).abs() < 1e-12);
    assert!((pp(&p, "alive") - (-exact).exp()).abs() < 1e-12);
    assert!((pp(&p, "damaged") + pp(&p, "alive") - 1.0).abs() < 1e-14);
    // Omega passes one before 2 s: the whole domain of measure one counts
    assert!(exact > 1.0);
    // a volume summed over elements: one up to rounding
    assert!((pp(&p, "volume") - 1.0).abs() < 1e-14);
}

#[test]
fn perfusion_stops_where_tissue_is_damaged() {
    // the damage fraction passes one half at ln 2 / rate
    let turn = 2f64.ln() / rate(333.15);
    let before = held(333.15, 0.1, (turn / 0.1).floor() as usize);
    let after = held(333.15, 0.1, (turn / 0.1).ceil() as usize);
    println!(
        "shutdown at t={turn:.4} s: before {} after {}",
        pp(&before, "perfusion"),
        pp(&after, "perfusion")
    );
    assert_eq!(pp(&before, "perfusion"), 2500.0);
    assert_eq!(pp(&after, "perfusion"), 0.0);
    assert_eq!(pp(&before, "volume"), 0.0);
}

#[test]
fn cem43_at_constant_temperature() {
    // above the breakpoint: 45 degrees Celsius for 10 minutes are 10 * 0.5^(43-45) = 40 minutes
    // below: 41 degrees Celsius for 10 minutes are 10 * 0.25^(43-41) = 0.625 minutes
    for (t, exact) in [(318.15, 40.0), (314.15, 0.625), (316.15, 10.0)] {
        let p = held(t, 30.0, 20);
        let error = (pp(&p, "cem43") / exact - 1.0).abs();
        println!(
            "cem43 at {t} K: {} min, exact {exact}, relative error {error:.3e}",
            pp(&p, "cem43")
        );
        assert!(error < 1e-11, "{error}");
    }
}

/// A plane wave absorbed in a slab between two faces at zero:
/// `T = c (1 - exp(-mu x)) + c (exp(-mu L) - 1) x / L`, `c = mu_a (1 - R) I / (k mu^2)`.
fn beam(n: usize) -> f64 {
    let p = run(&format!(
        "
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = {n}
  xmax = 0.01
[]
[Variables]
  [T]
  []
[]
[Kernels]
  [conduction]
    type = ADHeatConduction
    variable = T
    thermal_conductivity = 0.5
  []
  [laser]
    type = BeerLambertHeatSource
    variable = T
    absorption_coefficient = 200
    attenuation_coefficient = 300
    irradiance = 1e4
    specular_reflectance = 0.1
  []
[]
[BCs]
  [cold]
    type = DirichletBC
    variable = T
    boundary = 'left right'
    value = 0
  []
[]
[Functions]
  [exact]
    type = ParsedFunction
    expression = '40*(1-exp(-300*x)) + 40*(exp(-3)-1)*x/0.01'
  []
[]
[Postprocessors]
  [error]
    type = ElementL2Error
    variable = T
    function = exact
  []
  [norm]
    type = ElementL2Norm
    variable = T
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-12
[]
"
    ));
    pp(&p, "error") / pp(&p, "norm")
}

#[test]
fn beer_lambert_source() {
    let (coarse, fine) = (beam(20), beam(40));
    let order = (coarse / fine).log2();
    println!(
        "beer-lambert: relative L2 error {coarse:.4e} (n=20), {fine:.4e} (n=40), order {order:.3}"
    );
    assert!(fine < 1e-3, "{fine}");
    assert!((order - 2.0).abs() < 0.15, "{order}");
}
