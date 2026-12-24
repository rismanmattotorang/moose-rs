//! Checks of the whole solver against properties that hold for exact mathematics: convergence
//! rates, exact Jacobians, and independence of the thread count.

use mrs_actions::Options;
use mrs_assembly::Parts;
use mrs_core::ErrorKind;
use mrs_exec::{Executioner, Problem};
use std::path::Path;

fn build(text: &str) -> mrs_core::Result<(Problem, Executioner)> {
    let mut root = mrs_hit::parse("test.i", text)?;
    let used = mrs_hit::expand(&mut root)?.used;
    let (mut p, e) = mrs_actions::build(&root, Path::new("test.i"), &Options::default(), &used)?;
    p.console = false;
    Ok((p, e))
}

fn pp(p: &Problem, name: &str) -> f64 {
    p.fields.pps[p
        .pps
        .iter()
        .position(|q| q.name == name)
        .expect("postprocessor")]
}

/// The unit cube cut into six tetrahedra per cell, written to an Exodus file.
fn tetrahedra(n: usize, quadratic: bool, file: &Path) {
    use mrs_mesh::{ElemType, Mesh};
    let mut m = Mesh::new(3);
    let mut ids = std::collections::HashMap::new();
    // twice the lattice coordinates, so that midpoints are integers too
    let mut node = |m: &mut Mesh, p: [usize; 3]| {
        *ids.entry(p).or_insert_with(|| {
            m.nodes.push(p.map(|k| k as f64 / (2 * n) as f64));
            m.nodes.len() as u32 - 1
        })
    };
    let t = if quadratic {
        ElemType::Tet10
    } else {
        ElemType::Tet4
    };
    let mut sides = Vec::new();
    for c in 0..n * n * n {
        let base = [c % n, c / n % n, c / n / n];
        for (path, odd) in [
            ([0, 1, 2], false),
            ([1, 2, 0], false),
            ([2, 0, 1], false),
            ([0, 2, 1], true),
            ([1, 0, 2], true),
            ([2, 1, 0], true),
        ] {
            let mut v = vec![base.map(|b| 2 * b)];
            for axis in path {
                let mut q = v[v.len() - 1];
                q[axis] += 2;
                v.push(q);
            }
            if odd {
                v.swap(1, 2);
            }
            let mid = |a: usize, b: usize| std::array::from_fn(|k| (v[a][k] + v[b][k]) / 2);
            let mut all = v.clone();
            if quadratic {
                all.extend([
                    mid(0, 1),
                    mid(1, 2),
                    mid(0, 2),
                    mid(0, 3),
                    mid(1, 3),
                    mid(2, 3),
                ]);
            }
            let nodes: Vec<u32> = all.iter().map(|&q| node(&mut m, q)).collect();
            let e = m.n_elems() as u32;
            m.add_elem(t, &nodes, 1);
            for s in 0..t.n_sides() {
                let on = t.side_vertices(s);
                if (0..3).any(|k| {
                    [0, 2 * n]
                        .iter()
                        .any(|&x| on.iter().all(|&i| v[i as usize][k] == x))
                }) {
                    sides.push((e, s as u8));
                }
            }
        }
    }
    m.side_sets.insert(1, sides);
    let (x, _) = mrs_io::Exodus::from_mesh(&m);
    mrs_io::Writer::create(file, &x, &[]).expect("written");
}

/// -div grad u = f with a manufactured u, on elements of every ported shape.
fn manufactured(elem: &str, order: &str, dim: usize, n: usize) -> (f64, f64) {
    let (u, lap) = match dim {
        1 => ("sin(pi*x)", "-pi^2*sin(pi*x)"),
        2 => ("sin(pi*x)*cos(pi*y)", "-2*pi^2*sin(pi*x)*cos(pi*y)"),
        _ => (
            "sin(pi*x)*cos(pi*y)*exp(z)",
            "(1-2*pi^2)*sin(pi*x)*cos(pi*y)*exp(z)",
        ),
    };
    let (gx, gy, gz) = match dim {
        1 => ("pi*cos(pi*x)", "0", "0"),
        2 => ("pi*cos(pi*x)*cos(pi*y)", "-pi*sin(pi*x)*sin(pi*y)", "0"),
        _ => (
            "pi*cos(pi*x)*cos(pi*y)*exp(z)",
            "-pi*sin(pi*x)*sin(pi*y)*exp(z)",
            "sin(pi*x)*cos(pi*y)*exp(z)",
        ),
    };
    let sides = [
        "left right",
        "left right bottom top",
        "left right bottom top back front",
    ][dim - 1];
    let mut mesh = format!(
        " type = GeneratedMesh\n dim = {dim}\n nx = {n}\n ny = {n}\n nz = {n}\n elem_type = {elem}"
    );
    let mut sides = sides;
    if elem.starts_with("TET") {
        let file =
            std::env::temp_dir().join(format!("moose-rs-{}-{elem}-{n}.e", std::process::id()));
        tetrahedra(n, elem == "TET10", &file);
        mesh = format!(" type = FileMesh\n file = {}", file.display());
        sides = "1";
    }
    let text = format!(
        "[Mesh]\n{mesh}\n[]
         [Variables]\n [u]\n order = {order}\n []\n[]
         [Functions]
           [exact]\n type = ParsedGradFunction\n expression = '{u}'\n grad_x = '{gx}'\n grad_y = '{gy}'\n grad_z = '{gz}'\n []
           [force]\n type = ParsedFunction\n expression = '-({lap})'\n []
         []
         [Kernels]
           [d]\n type = Diffusion\n variable = u\n []
           [f]\n type = BodyForce\n variable = u\n function = force\n []
         []
         [BCs]\n [all]\n type = FunctionDirichletBC\n variable = u\n boundary = '{sides}'\n function = exact\n []\n[]
         [Postprocessors]
           [l2]\n type = ElementL2Error\n variable = u\n function = exact\n []
           [h1]\n type = ElementH1SemiError\n variable = u\n function = exact\n []
         []
         [Executioner]\n type = Steady\n solve_type = NEWTON\n[]"
    );
    let (mut p, e) = build(&text).expect("valid input");
    p.run(&e).expect("converges");
    (pp(&p, "l2"), pp(&p, "h1"))
}

#[test]
fn manufactured_solutions_converge_at_the_theoretical_rate() {
    for (elem, order, dim, k, n) in [
        ("EDGE2", "FIRST", 1, 1.0, 16),
        ("EDGE3", "SECOND", 1, 2.0, 8),
        ("QUAD4", "FIRST", 2, 1.0, 12),
        ("QUAD8", "SECOND", 2, 2.0, 6),
        ("QUAD9", "SECOND", 2, 2.0, 6),
        ("TRI3", "FIRST", 2, 1.0, 12),
        ("TRI6", "SECOND", 2, 2.0, 6),
        ("HEX8", "FIRST", 3, 1.0, 5),
        ("HEX27", "SECOND", 3, 2.0, 3),
        ("TET4", "FIRST", 3, 1.0, 5),
        ("TET10", "SECOND", 3, 2.0, 3),
    ] {
        let (a, b) = (
            manufactured(elem, order, dim, n),
            manufactured(elem, order, dim, 2 * n),
        );
        let (l2, h1) = ((a.0 / b.0).log2(), (a.1 / b.1).log2());
        println!("{elem:6} {order:6} L2 rate {l2:.3}  H1 rate {h1:.3}");
        assert!(
            (l2 - (k + 1.0)).abs() < 0.3,
            "{elem}: L2 rate {l2}, expected {}",
            k + 1.0
        );
        assert!((h1 - k).abs() < 0.2, "{elem}: H1 rate {h1}, expected {k}");
    }
}

/// A nonlinear, coupled, transient problem that uses kernels, materials and boundary terms.
const COUPLED: &str = "
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 7
  ny = 5
  elem_type = QUAD9
[]
[Variables]
  [u]\n order = SECOND\n []
  [v]\n []
[]
[ICs]
  [u]\n type = FunctionIC\n variable = u\n function = '1+x*y+0.3*sin(5*x)'\n []
  [v]\n type = FunctionIC\n variable = v\n function = '2-x+y*y'\n []
[]
[Kernels]
  [ut]\n type = ADTimeDerivative\n variable = u\n []
  [ud]\n type = ADMatDiffusion\n variable = u\n diffusivity = k\n []
  [uv]\n type = ADCoupledForce\n variable = u\n v = v\n []
  [vd]\n type = ADDiffusion\n variable = v\n []
  [vu]\n type = ADCoupledTimeDerivative\n variable = v\n v = u\n []
  [vr]\n type = ADMatReaction\n variable = v\n reaction_rate = r\n []
[]
[Materials]
  [k]\n type = ADParsedMaterial\n property_name = k\n coupled_variables = 'u v'\n expression = '1+u^2*v'\n []
  [r]\n type = ADParsedMaterial\n property_name = r\n coupled_variables = 'u v'\n expression = 'exp(-u)*v'\n []
[]
[BCs]
  [a]\n type = ADVacuumBC\n variable = u\n boundary = 'left top'\n []
  [b]\n type = DirichletBC\n variable = v\n boundary = bottom\n value = 1\n []
  [c]\n type = ADMatchedValueBC\n variable = u\n v = v\n boundary = right\n []
[]
[Executioner]
  type = Transient
  num_steps = 3
  dt = 0.05
[]";

/// Discontinuous unknowns on two blocks with the terms of the faces between them.
const FACES: &str = "[Mesh]\n[m]\ntype=GeneratedMeshGenerator\ndim=2\nnx=6\nny=5\nelem_type=QUAD9\n[]
    [half]\ntype=SubdomainBoundingBoxGenerator\ninput=m\nblock_id=1\nbottom_left='0.5 0 0'\ntop_right='1 1 0'\n[]
    [mid]\ntype=SideSetsBetweenSubdomainsGenerator\ninput=half\nprimary_block=0\npaired_block=1\nnew_boundary=mid\n[]\n[]
    [Variables]\n[u]\nfamily=MONOMIAL\norder=FIRST\nblock=0\n[]\n[v]\nfamily=L2_LAGRANGE\norder=SECOND\nblock=1\n[]\n[]
    [ICs]\n[u]\ntype=FunctionIC\nvariable=u\nfunction='1+x*y'\n[]\n[v]\ntype=FunctionIC\nvariable=v\nfunction='2-x+y'\n[]\n[]
    [Kernels]\n[u]\ntype=ADMatDiffusion\nvariable=u\ndiffusivity=k\n[]\n[v]\ntype=Diffusion\nvariable=v\n[]
    [ut]\ntype=TimeDerivative\nvariable=u\n[]\n[]
    [DGKernels]\n[u]\ntype=ADDGDiffusion\nvariable=u\nsigma=6\nepsilon=-1\ndiff=k\nblock=0\n[]
    [c]\ntype=DGConvection\nvariable=u\nvelocity='1 2 0'\nblock=0\n[]
    [v]\ntype=DGDiffusion\nvariable=v\nsigma=6\nepsilon=1\nblock=1\n[]\n[]
    [InterfaceKernels]\n[p]\ntype=ADPenaltyInterfaceDiffusion\nvariable=u\nneighbor_var=v\nboundary=mid\npenalty=3\n[]
    [d]\ntype=InterfaceDiffusion\nvariable=u\nneighbor_var=v\nboundary=mid\nD=k\nD_neighbor=2\n[]\n[]
    [BCs]\n[l]\ntype=DGFunctionDiffusionDirichletBC\nvariable=u\nboundary=left\nfunction=y\nsigma=6\nepsilon=-1\ndiff=k\n[]\n[]
    [Materials]\n[k]\ntype=ADParsedMaterial\nproperty_name=k\ncoupled_variables=u\nexpression='1+u*u'\nblock=0\n[]\n[other]\ntype=GenericConstantMaterial\nprop_names=c\nprop_values=1\nblock=1\n[]\n[]
    [Executioner]\ntype=Transient\nnum_steps=2\ndt=0.1\nsolve_type=NEWTON\n[]";

#[test]
fn jacobian_agrees_with_differences_of_the_residual() {
    differentiates(&COUPLED.replace("ADVacuumBC", "VacuumBC"));
}

#[test]
fn jacobian_of_face_terms_agrees_with_differences() {
    differentiates(FACES);
}

/// The input with all terms on a mesh that two more unknowns displace.
fn displaced(text: &str) -> String {
    let more = "[GlobalParams]\nuse_displaced_mesh=true\n[]
        [Mesh]\ndisplacements='dx dy'\n[]
        [Variables]\n[dx]\n[]\n[dy]\n[]\n[]
        [ICs]\n[dx]\ntype=FunctionIC\nvariable=dx\nfunction='0.1*x*y+0.02*sin(4*y)'\n[]
        [dy]\ntype=FunctionIC\nvariable=dy\nfunction='0.05*x*x-0.1*y'\n[]\n[]
        [Kernels]\n[dx]\ntype=Diffusion\nvariable=dx\n[]\n[dy]\ntype=Diffusion\nvariable=dy\n[]
        [fy]\ntype=BodyForce\nvariable=dy\nfunction='x*x*y'\n[]\n[]
        [NodalKernels]\n[n]\ntype=UserForcingFunctionNodalKernel\nvariable=dx\nfunction='x*y*y'\n[]\n[]
        [BCs]\n[dx]\ntype=FunctionDirichletBC\nvariable=dx\nboundary=top\nfunction='x*x+y'\npreset=false\n[]
        [dn]\ntype=FunctionNeumannBC\nvariable=dy\nboundary=right\nfunction='x*y'\n[]\n[]";
    format!("{text}\n{more}")
}

#[test]
fn jacobian_on_a_moving_mesh_agrees_with_differences() {
    differentiates(&displaced(&COUPLED.replace("ADVacuumBC", "VacuumBC")));
    // the size of an element in the penalty has no derivative, as in MOOSE
    differentiates(&displaced(&FACES.replace("sigma=6", "sigma=0")));
}

fn differentiates(text: &str) {
    let (mut p, _) = build(text).expect("valid input");
    p.apply_ics().expect("initial conditions");
    let n = p.fields.u.len();
    // u_dot = c (u - u_old)
    let c = 20.0;
    p.fields.dudot = c;
    let u0 = p.fields.u.clone();
    let old: Vec<f64> = u0.iter().map(|x| 0.9 * x).collect();
    let residual = |p: &mut Problem, u: &[f64]| {
        p.fields.u = u.to_vec();
        p.fields.u_dot = u.iter().zip(&old).map(|(a, b)| c * (a - b)).collect();
        let mut r = vec![0.0; n];
        p.asm
            .residual(&p.physics, &p.fields.state(), Parts::ALL, &mut r)
            .expect("residual");
        p.asm.nodal_bcs(&p.physics, &p.fields.state(), &mut r, None);
        r
    };
    let plain = residual(&mut p, &u0);
    let mut j = p.asm.matrix();
    let mut r = vec![0.0; n];
    p.asm
        .jacobian(&p.physics, &p.fields.state(), Parts::ALL, &mut r, &mut j)
        .expect("jacobian");
    p.asm
        .nodal_bcs(&p.physics, &p.fields.state(), &mut r, Some(&mut j));
    let scale = plain.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    assert!(
        plain
            .iter()
            .zip(&r)
            .all(|(a, b)| (a - b).abs() <= 1e-13 * scale),
        "residuals differ"
    );
    // along a few directions, by central differences
    for seed in 1..=4u64 {
        let d: Vec<f64> = (0..n as u64)
            .map(|i| ((i * 7919 + seed * 104_729) % 1000) as f64 / 500.0 - 1.0)
            .collect();
        let h = 1e-6;
        let at = |s: f64| {
            u0.iter()
                .zip(&d)
                .map(|(u, d)| u + s * h * d)
                .collect::<Vec<_>>()
        };
        let (up, down) = (residual(&mut p, &at(1.0)), residual(&mut p, &at(-1.0)));
        let mut jd = vec![0.0; n];
        j.mul(&d, &mut jd);
        let size = jd.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        for i in 0..n {
            let fd = (up[i] - down[i]) / (2.0 * h);
            assert!(
                (fd - jd[i]).abs() < 1e-7 * size,
                "row {i}: difference {fd}, dual numbers {}",
                jd[i]
            );
        }
    }
}

#[test]
fn results_do_not_depend_on_the_thread_count() {
    let field = COUPLED.replace("ADVacuumBC", "VacuumBC");
    // every element adds to the row of the scalar variable
    let scalar = field.clone()
        + "[Variables]\n[l]\nfamily=SCALAR\n[]\n[]
        [Kernels]\n[m]\ntype=ADScalarLMKernel\nvariable=u\nkappa=l\npp_name=area\nvalue=1.3\n[]\n[]
        [ScalarKernels]\n[n]\ntype=NullScalarKernel\nvariable=l\n[]\n[]
        [Postprocessors]\n[area]\ntype=VolumePostprocessor\nexecute_on=INITIAL\n[]\n[]";
    for text in [&field[..], &scalar, MEMORY, FACES] {
        same_on_all_threads(text);
    }
}

/// Materials with memory in the volume and on one boundary, where another one gives `m`.
const MEMORY: &str = "[Mesh]\ntype=GeneratedMesh\ndim=2\nnx=5\nny=4\n[]
    [Variables]\n[u]\n[]\n[]
    [Kernels]\n[t]\ntype=TimeDerivative\nvariable=u\n[]\n[d]\ntype=MatDiffusionTest\nvariable=u\nprop_name=diffusivity\n[]\n[]
    [BCs]\n[l]\ntype=DirichletBC\nvariable=u\nboundary=left\nvalue=0\n[]
    [r]\ntype=MTBC\nvariable=u\nboundary=right\ngrad=1\nprop_name=s\n[]
    [t]\ntype=MTBC\nvariable=u\nboundary=top\ngrad=0.1\nprop_name=s\n[]\n[]
    [Materials]\n[k]\ntype=StatefulMaterial\ninitial_diffusivity=0.5\nmultiplier=2\n[]
    [s]\ntype=ParsedMaterial\nproperty_name=s\nmaterial_property_names='diffusivity p:=Old[diffusivity] q:=Older[diffusivity]'\nexpression='diffusivity+10*p+100*q'\nboundary='right top'\n[]\n[]
    [Postprocessors]\n[k]\ntype=ElementAverageMaterialProperty\nmat_prop=diffusivity\n[]
    [s]\ntype=SideIntegralMaterialProperty\nproperty=s\nboundary=right\n[]\n[]
    [Executioner]\ntype=Transient\nnum_steps=4\ndt=0.1\nsolve_type=NEWTON\n[]";

#[test]
fn materials_remember_two_steps() {
    let (mut p, e) = build(MEMORY).expect("valid input");
    p.run(&e).expect("converges");
    // 0.5 doubled in each of four steps
    assert!((pp(&p, "k") - 8.0).abs() < 1e-12);
    assert!((pp(&p, "s") - (8.0 + 40.0 + 200.0)).abs() < 1e-10);
}

fn same_on_all_threads(text: &str) {
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("pool");
        pool.install(|| {
            let (mut p, e) = build(text).expect("valid input");
            p.run(&e).expect("converges");
            p.fields.u.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        })
    };
    let one = run(1);
    assert!(one.iter().any(|&b| b != 0));
    for n in [2, 3, 7] {
        assert_eq!(one, run(n), "{n} threads");
    }
}

/// Backward Euler is first order in time; BDF2 and Crank-Nicolson are second order.
#[test]
fn time_integrators_have_their_order() {
    let error = |method: &str, implicit: bool, steps: usize| {
        let (keys, block) = match method.split_once(' ') {
            Some((class, more)) => (
                "solve_type = LINEAR".to_owned(),
                format!("[TimeIntegrator]\n type = {class}\n {more}\n []"),
            ),
            None if method.contains('-') => (format!("scheme = {method}"), String::new()),
            None => (
                String::new(),
                format!("[TimeIntegrator]\n type = {method}\n []"),
            ),
        };
        let text = format!(
            "[Mesh]\n type = GeneratedMesh\n dim = 1\n nx = 1\n[]
             [Variables]\n [u]\n initial_condition = 1\n []\n[]
             [Kernels]\n [t]\n type = TimeDerivative\n variable = u\n []\n [r]\n type = Reaction\n variable = u\n implicit = {implicit}\n []\n[]
             [Postprocessors]\n [u]\n type = ElementAverageValue\n variable = u\n []\n[]
             [Executioner]\n type = Transient\n {keys}\n num_steps = {steps}\n dt = {}\n nl_rel_tol = 1e-13\n {block}\n[]",
            1.0 / steps as f64
        );
        let (mut p, e) = build(&text).expect("valid input");
        p.run(&e).expect("converges");
        (pp(&p, "u") - (-1.0f64).exp()).abs()
    };
    for (method, order, steps) in [
        ("implicit-euler", 1.0, 20),
        ("bdf2", 2.0, 20),
        ("crank-nicolson", 2.0, 20),
        ("ImplicitMidpoint", 2.0, 20),
        ("LStableDirk2", 2.0, 20),
        ("LStableDirk3", 3.0, 20),
        ("LStableDirk4", 4.0, 10),
        ("AStableDirk4", 4.0, 20),
        ("ActuallyExplicitEuler solve_type = lumped", 1.0, 40),
        ("ExplicitSSPRungeKutta order = 1", 1.0, 40),
        ("ExplicitSSPRungeKutta order = 2", 2.0, 40),
        ("ExplicitSSPRungeKutta order = 3", 3.0, 20),
        ("explicit-euler", 1.0, 40),
        ("ExplicitMidpoint", 2.0, 40),
        ("Heun", 2.0, 40),
        ("Ralston", 2.0, 40),
        ("ExplicitTVDRK2", 2.0, 40),
    ] {
        // the kernels of these methods are taken at the old solution
        let implicit = ![
            "explicit-euler",
            "ExplicitMidpoint",
            "Heun",
            "Ralston",
            "ExplicitTVDRK2",
        ]
        .contains(&method);
        let method = if method == "bdf2" { "BDF2" } else { method };
        let rate = (error(method, implicit, steps) / error(method, implicit, 2 * steps)).log2();
        println!("{method}: order {rate:.3}");
        assert!((rate - order).abs() < 0.15, "{method}: order {rate}");
    }
}

#[test]
fn faulty_inputs_are_reported_with_their_place() {
    let base = "[Mesh]\n type = GeneratedMesh\n dim = 1\n[]\n[Variables]\n [u]\n []\n[]\n";
    let run = "[Executioner]\n type = Steady\n[]\n";
    for (extra, kind, part) in [
        (
            "[Kernels]\n [d]\n type = Diffusoin\n variable = u\n []\n[]",
            ErrorKind::Input,
            "Diffusoin",
        ),
        (
            "[Kernels]\n [d]\n type = Diffusion\n variable = w\n []\n[]",
            ErrorKind::Input,
            "w",
        ),
        (
            "[Kernels]\n [d]\n type = Diffusion\n variable = u\n nope = 1\n []\n[]",
            ErrorKind::Input,
            "unused parameter 'Kernels/d/nope'",
        ),
        (
            "[Kernels]\n [d]\n type = Diffusion\n variable = u\n []\n[]\n[Bounds]\n [b]\n type = ConstantBounds\n []\n[]",
            ErrorKind::NotPorted,
            "Bounds",
        ),
        ("", ErrorKind::Input, "u"),
    ] {
        let e = build(&format!("{base}{extra}\n{run}"))
            .err()
            .unwrap_or_else(|| panic!("accepted: {extra}"));
        assert_eq!(e.kind, kind, "{e}");
        assert!(e.to_string().contains(part), "{e}");
    }
}

/// Two plates of conductivity 1 and thickness 1 beside a gap of width 1, with `ny` elements
/// across the second one.
fn gap(ny: usize, more: &str) -> String {
    format!(
        "[Mesh]\n[a]\ntype=GeneratedMeshGenerator\ndim=2\nnx=2\nny=3\n[]
        [b]\ntype=GeneratedMeshGenerator\ndim=2\nnx=2\nny={ny}\nxmin=2\nxmax=3\nboundary_id_offset=10\nboundary_name_prefix=b\n[]
        [all]\ntype=CombinerGenerator\ninputs='a b'\n[]\n[]
        [Variables]\n[u]\n[]\n[]
        [Kernels]\n[d]\ntype=HeatConduction\nvariable=u\n[]\n[]
        [BCs]\n[hot]\ntype=DirichletBC\nvariable=u\nboundary=left\nvalue=1\n[]
        [cold]\ntype=DirichletBC\nvariable=u\nboundary=b_right\nvalue=0\n[]\n[]
        [Materials]\n[k]\ntype=HeatConductionMaterial\nthermal_conductivity=1\nspecific_heat=1\n[]\n[]
        [ThermalContact]\n[c]\ntype=GapHeatTransfer\nvariable=u\nprimary=right\nsecondary=b_left\n{more}\n[]\n[]
        [Postprocessors]\n[near]\ntype=SideAverageValue\nvariable=u\nboundary=right\n[]
        [far]\ntype=SideAverageValue\nvariable=u\nboundary=b_left\n[]
        [in]\ntype=SideDiffusiveFluxIntegral\nvariable=u\nboundary=left\ndiffusivity=thermal_conductivity\n[]
        [out]\ntype=SideDiffusiveFluxIntegral\nvariable=u\nboundary=b_right\ndiffusivity=thermal_conductivity\n[]\n[]
        [Executioner]\ntype=Steady\nsolve_type=NEWTON\nnl_rel_tol=1e-11\n[]"
    )
}

/// Conduction in a gap adds its resistance to those of the plates.
#[test]
fn a_gap_is_a_resistance_in_series() {
    let plain = "emissivity_primary=0\nemissivity_secondary=0\ngap_conductivity=0.5";
    // values at the quadrature points are exact on meshes that do not match
    for (ny, quadrature) in [(3, false), (3, true), (4, true)] {
        let text = gap(ny, &format!("{plain}\nquadrature={quadrature}"));
        let (mut p, e) = build(&text).expect("valid input");
        p.run(&e).expect("converges");
        for (name, value) in [("near", 0.75), ("far", 0.25), ("in", -0.25), ("out", 0.25)] {
            let v = pp(&p, name);
            assert!((v - value).abs() < 1e-9, "{ny} {quadrature} {name}: {v}");
        }
    }
}

/// What leaves one side enters the other, whatever the meshes.
#[test]
fn sources_across_a_gap_conserve_the_flux() {
    let text = gap(5, "gap_conductivity=0.5");
    let (mut p, e) = build(&text).expect("valid input");
    p.run(&e).expect("converges");
    let (a, b) = (pp(&p, "in"), pp(&p, "out"));
    assert!(a < -0.1 && (a + b).abs() < 1e-9, "{a} {b}");
    same_on_all_threads(&text);
}

/// A region without losses, heated at three points: inside an element, on an edge between two
/// elements and on a node of four. `controls` act on the sources over ten steps of 0.1.
fn heated(controls: &str) -> String {
    let source = |name: &str, point: &str, value: f64| {
        format!(
            "[{name}]\ntype=ConstantPointSource\nvariable=u\npoint='{point}'\nvalue={value}\n[]\n"
        )
    };
    let sources = [
        source("inside", "0.3 0.1 0", 2.0),
        source("edge", "0.25 0.6 0", 3.0),
        source("node", "0.5 0.5 0", 5.0),
    ];
    format!(
        "[Mesh]\ntype=GeneratedMesh\ndim=2\nnx=4\nny=4\n[]\n[Variables]\n[u]\n[]\n[]
        [Kernels]\n[t]\ntype=TimeDerivative\nvariable=u\n[]\n[d]\ntype=Diffusion\nvariable=u\n[]\n[]
        [DiracKernels]\n{}[]\n[Controls]\n{controls}\n[]
        [Postprocessors]\n[heat]\ntype=ElementIntegralVariablePostprocessor\nvariable=u\n[]\n[]
        [Executioner]\ntype=Transient\nnum_steps=10\ndt=0.1\nsolve_type=NEWTON\nnl_rel_tol=1e-12\nnl_abs_tol=1e-14\n[]",
        sources.concat()
    )
}

/// All that the sources supply stays in the region, whichever elements share a point, and
/// whatever a control does to the sources.
#[test]
fn controlled_point_sources_supply_what_they_say() {
    let begin = "execute_on='INITIAL TIMESTEP_BEGIN'";
    let period = format!(
        "[a]\ntype=TimePeriod\nenable_objects='DiracKernels/node'\nstart_time=0.25\nend_time=0.55\n{begin}\n[]"
    );
    let ramp = format!(
        "[b]\ntype=RealFunctionControl\nparameter='DiracKernel::inside/value'\nfunction='10*t'\n{begin}\n[]"
    );
    for (controls, heat) in [
        (String::new(), 10.0),
        // three steps of the source on the node
        (period.clone(), 5.0 + 3.0 * 0.5),
        // 10 dt sum of the times
        (ramp.clone(), 8.0 + 5.5),
        (format!("{period}\n{ramp}"), 3.0 + 1.5 + 5.5),
    ] {
        let text = heated(&controls);
        let (mut p, e) = build(&text).expect("valid input");
        p.run(&e).expect("converges");
        let v = pp(&p, "heat");
        assert!((v - heat).abs() < 1e-10, "{controls}: {v} is not {heat}");
        same_on_all_threads(&text);
    }
}

/// The reporters of the mesh and of a variable agree with what is known about both.
#[test]
fn reporters_tell_the_truth() {
    let text = "[Mesh]\n[g]\ntype=GeneratedMeshGenerator\ndim=2\nnx=4\nny=2\nxmax=2\n[]\n[]
        [Problem]\nsolve=false\n[]\n[Variables]\n[u]\n[]\n[]
        [AuxVariables]\n[c]\norder=CONSTANT\nfamily=MONOMIAL\n[InitialCondition]\ntype=FunctionIC\nfunction=1+x\n[]\n[]\n[]
        [Reporters]
        [mesh]\ntype=MeshInfo\nitems='num_nodes sidesets subdomains'\nsideset_items='volume num_elems'\nsubdomain_items='volume elem_types'\n[]
        [c]\ntype=ElementVariableStatistics\ncoupled_var=c\n[]
        [top]\ntype=ParsedScalarReporter\nscalar_reporter_names='c/max c/integral'\nscalar_reporter_symbols='a b'\nexpression='a*b'\n[]
        []\n[Executioner]\ntype=Steady\n[]";
    let (mut p, e) = build(text).expect("valid input");
    p.run(&e).expect("runs");
    let of = |object: &str, name: &str| {
        let i = p.pps.iter().position(|q| q.name == object).expect(object);
        let mut all = p.fields.held[i].reported.iter();
        all.find(|r| r.name == name).expect(name).value.clone()
    };
    let near = |v: &serde_json::Value, want: f64| {
        (v.as_f64()).is_some_and(|v| (v - want).abs() < 1e-12 * want.abs().max(1.0))
    };
    assert_eq!(of("mesh", "num_nodes"), 15);
    let sides = of("mesh", "sidesets");
    for (k, length, n) in [(0, 2.0, 4), (1, 1.0, 2), (2, 2.0, 4), (3, 1.0, 2)] {
        assert!(near(&sides[k]["volume"], length) && sides[k]["num_elems"] == n);
    }
    let block = &of("mesh", "subdomains")[0];
    assert!(near(&block["volume"], 2.0) && block["elem_types"][0] == "QUAD4");
    // 1 + x at the centres 0.25, 0.75, 1.25 and 1.75
    for (n, v) in [
        ("max", 2.75),
        ("min", 1.25),
        ("average", 2.0),
        ("integral", 4.0),
    ] {
        assert!(near(&of("c", n), v), "{n}");
    }
    assert!(near(&of("top", "result"), 11.0));
}

/// A run that stops half way and goes on from its checkpoint ends with the same bits as one
/// without a break.
#[test]
fn a_recovered_run_is_the_same_to_the_last_bit() {
    let dir = std::env::temp_dir().join(format!("mrs-recover-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a directory");
    for (k, scheme) in ["implicit-euler", "bdf2", "crank-nicolson"]
        .iter()
        .enumerate()
    {
        let text = format!(
            "[Mesh]\ntype=GeneratedMesh\ndim=2\nnx=5\nny=4\nelem_type=QUAD9\n[]
            [Variables]\n[u]\norder=SECOND\ninitial_condition=0.3\n[]\n[]
            [AuxVariables]\n[a]\norder=CONSTANT\nfamily=MONOMIAL\n[]\n[]
            [Kernels]\n[t]\ntype=TimeDerivative\nvariable=u\n[]\n[d]\ntype=MatDiffusion\nvariable=u\ndiffusivity=diffusivity\n[]\n[]
            [AuxKernels]\n[a]\ntype=ParsedAux\nvariable=a\ncoupled_variables=u\nexpression='u^2'\n[]\n[]
            [Materials]\n[s]\ntype=StatefulTest\nprop_names=diffusivity\nprop_values=0.1\n[]\n[]
            [Functions]\n[side]\ntype=ParsedFunction\nexpression='1+sin(9*t)*y'\n[]\n[]
            [BCs]\n[l]\ntype=FunctionDirichletBC\nvariable=u\nboundary=left\nfunction=side\n[]\n[]
            [Postprocessors]\n[mean]\ntype=ElementAverageValue\nvariable=u\n[]\n[most]\ntype=TimeExtremeValue\npostprocessor=mean\n[]\n[]
            [Executioner]\ntype=Transient\nscheme={scheme}\nnum_steps=9\n[TimeStepper]\ntype=IterationAdaptiveDT\ndt=0.01\ngrowth_factor=1.3\n[]\n[]
            [Outputs]\nfile_base={}\n[]",
            dir.join(format!("run{k}")).display()
        );
        let run = |options: &Options| {
            let mut root = mrs_hit::parse("test.i", &text).expect("valid syntax");
            let used = mrs_hit::expand(&mut root).expect("valid syntax").used;
            let (mut p, e) =
                mrs_actions::build(&root, Path::new("test.i"), options, &used).expect("valid");
            p.console = false;
            p.run(&e).expect("runs");
            p
        };
        let whole = run(&Options::default());
        let half = run(&Options {
            half_transient: true,
            ..Options::default()
        });
        assert_ne!(half.fields.u, whole.fields.u);
        let rest = run(&Options {
            recover: Some(None),
            ..Options::default()
        });
        let state = |p: &Problem| {
            let f = &p.fields;
            let all = [&f.u, &f.u_old, &f.u_older, &f.aux, &f.pps, &f.remembered];
            let bits = |v: &Vec<f64>| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            (all.map(bits), f.t.to_bits(), f.dt.to_bits(), f.step)
        };
        assert!(!whole.fields.remembered.is_empty(), "no stateful property");
        assert!(state(&rest) == state(&whole), "{scheme}");
        assert!(half.fields.step < whole.fields.step);
    }
    std::fs::remove_dir_all(&dir).expect("removed");
}

/// Nodes that are forced to one value exchange heat but neither gain nor lose any. The kinematic
/// law passes on the heat that flows but, as in MOOSE, not the heat that is stored, so that it is
/// tested without a time derivative.
#[test]
fn constraints_between_nodes_conserve() {
    let text = |law: &str, kernels: &str, bcs: &str, run: &str| {
        format!(
            "[Mesh]\ntype=GeneratedMesh\ndim=2\nnx=4\nny=4\n[]\n[Variables]\n[u]\n[]\n[]
            [Kernels]\n{kernels}\n[d]\ntype=Diffusion\nvariable=u\n[]
            [f]\ntype=BodyForce\nvariable=u\nfunction=10*y*y\n[]\n[]\n[BCs]\n{bcs}\n[]
            [Constraints]\n[c]\ntype=EqualValueBoundaryConstraint\nvariable=u\nsecondary=right\npenalty=1e6\nformulation={law}\n[]\n[]
            [Postprocessors]\n[heat]\ntype=ElementIntegralVariablePostprocessor\nvariable=u\n[]
            [left]\ntype=SideIntegralVariablePostprocessor\nvariable=u\nboundary=left\n[]
            [most]\ntype=NodalExtremeValue\nvariable=u\nboundary=right\n[]
            [least]\ntype=NodalExtremeValue\nvariable=u\nboundary=right\nvalue_type=min\n[]\n[]
            [Executioner]\n{run}\nsolve_type=NEWTON\nnl_rel_tol=1e-12\nnl_abs_tol=1e-11\n[]"
        )
    };
    let storage = "[t]\ntype=TimeDerivative\nvariable=u\n[]";
    let steps = "type=Transient\nnum_steps=5\ndt=0.1";
    let input = text("penalty", storage, "", steps);
    let (mut p, e) = build(&input).expect("valid input");
    p.run(&e).expect("converges");
    let (heat, apart) = (pp(&p, "heat"), pp(&p, "most") - pp(&p, "least"));
    assert!(
        (heat - 10.0 / 3.0 * 0.5).abs() < 1e-8 && apart.abs() < 1e-5,
        "{heat} {apart}"
    );
    same_on_all_threads(&input);
    // all heat leaves by the left side, where the flux equals the value
    let out = "[out]\ntype=VacuumBC\nvariable=u\nboundary=left\nalpha=2\n[]";
    let input = text("kinematic", "", out, "type=Steady");
    let (mut p, e) = build(&input).expect("valid input");
    p.run(&e).expect("converges");
    let (left, apart) = (pp(&p, "left"), pp(&p, "most") - pp(&p, "least"));
    assert!(
        (left - 10.0 / 3.0).abs() < 1e-8 && apart.abs() < 1e-10,
        "{left} {apart}"
    );
    same_on_all_threads(&input);
}

/// Two equations whose coefficients differ by 18 orders of magnitude: scaling brings their
/// residuals together and leaves the solution alone.
#[test]
fn automatic_scaling_leaves_the_solution() {
    for more in [
        "",
        "resid_vs_jac_scaling_param=0.5",
        "off_diagonals_in_auto_scaling=true\ncompute_scaling_once=false",
        "scaling_group_variables='u v'",
        "ignore_variables_for_autoscaling=v",
    ] {
        let text = format!(
            "[Mesh]\ntype=GeneratedMesh\ndim=1\nnx=8\n[]\n[Variables]\n[u]\n[]\n[v]\n[]\n[]
            [Kernels]\n[u]\ntype=CoefDiffusion\nvariable=u\ncoef=1e-9\n[]\n[v]\ntype=CoefDiffusion\nvariable=v\ncoef=1e9\n[]
            [f]\ntype=BodyForce\nvariable=u\nvalue=1e-9\n[]\n[]
            [BCs]\n[u]\ntype=DirichletBC\nvariable=u\nboundary='left right'\nvalue=0\n[]
            [l]\ntype=DirichletBC\nvariable=v\nboundary=left\nvalue=0\n[]\n[r]\ntype=DirichletBC\nvariable=v\nboundary=right\nvalue=1\n[]\n[]
            [Postprocessors]\n[u]\ntype=PointValue\nvariable=u\npoint='0.5 0 0'\n[]\n[v]\ntype=PointValue\nvariable=v\npoint='0.5 0 0'\n[]\n[]
            [Executioner]\ntype=Steady\nsolve_type=NEWTON\nautomatic_scaling=true\n{more}\n[]"
        );
        let (mut p, e) = build(&text).expect("valid input");
        p.run(&e).expect("converges");
        let (u, v) = (pp(&p, "u"), pp(&p, "v"));
        assert!(
            (u - 0.125).abs() < 1e-9 && (v - 0.5).abs() < 1e-9,
            "{more}: {u} {v}"
        );
        same_on_all_threads(&text);
    }
}
