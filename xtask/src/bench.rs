//! Speed comparison with the reference build of MOOSE (hypothesis H1).
//!
//! Both programs run the same input on one thread. Processor time and instructions of the whole
//! process are read from `/usr/bin/time`, so that other programs on the machine disturb the
//! result little. For the assembly every case runs with two counts of assemblies, and the
//! difference removes start-up. One assembly is what one Newton iteration needs: a residual, and
//! a Jacobian.

use crate::{Res, root};
use std::path::Path;
use std::process::Command;

struct Cost {
    seconds: f64,
    instructions: f64,
}

/// Smallest cost over some runs.
fn cost(dir: &Path, program: &Path, args: &[&str], runs: usize) -> Res<Cost> {
    let mut best = Cost {
        seconds: f64::INFINITY,
        instructions: f64::INFINITY,
    };
    for _ in 0..runs {
        let o = Command::new("/usr/bin/time")
            .current_dir(dir)
            .arg("-l")
            .arg(program)
            .args(args)
            .output()?;
        let text = String::from_utf8_lossy(&o.stderr).into_owned();
        if !o.status.success() {
            let out = String::from_utf8_lossy(&o.stdout).into_owned();
            return Err(format!("{} failed: {out}{text}", program.display()).into());
        }
        let field = |name: &str| -> Res<f64> {
            let words: Vec<&str> = text.split_whitespace().collect();
            let at = words.windows(2).position(|w| w[1] == name);
            Ok(words[at.ok_or("this needs the BSD time command (macOS)")?].parse()?)
        };
        best.seconds = best.seconds.min(field("user")?);
        best.instructions = best.instructions.min(field("instructions")?);
    }
    Ok(best)
}

fn input(element: &str, n: usize, ad: bool, solver: &str) -> String {
    let dim = if ["TRI3", "QUAD4", "QUAD9"].contains(&element) {
        2
    } else {
        3
    };
    let order = if ["QUAD9", "HEX27"].contains(&element) {
        "SECOND"
    } else {
        "FIRST"
    };
    let physics = if ad {
        "[Kernels]\n[t]\ntype=ADTimeDerivative\nvariable=u\n[]\n[d]\ntype=ADMatDiffusion\nvariable=u
        diffusivity=k\n[]\n[]\n[Materials]\n[k]\ntype=ADParsedMaterial\nproperty_name=k
        coupled_variables=u\nexpression='1+u*u'\n[]\n[]"
    } else {
        "[Kernels]\n[t]\ntype=TimeDerivative\nvariable=u\n[]\n[d]\ntype=Diffusion\nvariable=u\n[]\n[]"
    };
    format!(
        "[Mesh]\ntype=GeneratedMesh\ndim={dim}\nnx={n}\nny={n}\nnz={}\nelem_type={element}\n[]
        [Variables]\n[u]\norder={order}\n[]\n[]\n{physics}
        [BCs]\n[l]\ntype=DirichletBC\nvariable=u\nboundary=left\nvalue=1\n[]
        [r]\ntype=DirichletBC\nvariable=u\nboundary=right\nvalue=0\n[]\n[]
        [Executioner]\ntype=Transient\ndt=0.01\nnum_steps=2\n{solver}\n[]\n",
        if dim == 3 { n } else { 0 }
    )
}

pub fn bench(args: &[&str]) -> Res<()> {
    let runs = args.first().map_or(Ok(3), |a| a.parse())?;
    let ours = root().join("target/release/moose-rs");
    let moose = root().join("oracle/moose/test/moose_test-opt");
    let dir = root().join("target/bench");
    std::fs::create_dir_all(&dir)?;
    println!("Assembly: residual and Jacobian, one thread, least of {runs} runs\n");
    println!(
        "| Element | Elements | Physics | MOOSE, ms | moose-rs, ms | Ratio of time | Ratio of instructions |"
    );
    println!("|---|---:|---|---:|---:|---:|---:|");
    // no real linear solve in MOOSE: one step of Richardson that leaves the solution as it is
    let quick = "solve_type=LINEAR\npetsc_options_iname='-pc_type -ksp_type -ksp_max_it -ksp_richardson_scale'
        petsc_options_value='none richardson 1 1e-30'";
    let file = "bench.i";
    for (element, n, count) in [
        ("TRI3", 120, 28_800),
        ("QUAD4", 150, 22_500),
        ("QUAD9", 90, 8_100),
        ("TET4", 12, 41_472),
        ("HEX8", 24, 13_824),
        ("HEX27", 10, 1_000),
    ] {
        for ad in [false, true] {
            std::fs::write(dir.join(file), input(element, n, ad, quick))?;
            let per = |program: &Path, few: Vec<&str>, many: Vec<&str>| -> Res<Cost> {
                let a = cost(&dir, program, &few, runs)?;
                let b = cost(&dir, program, &many, runs)?;
                Ok(Cost {
                    seconds: (b.seconds - a.seconds) / 10.0,
                    instructions: (b.instructions - a.instructions) / 10.0,
                })
            };
            let steps = |s| vec!["-i", file, s];
            let m = per(
                &moose,
                steps("Executioner/num_steps=2"),
                steps("Executioner/num_steps=12"),
            )?;
            let repeat = |n| {
                let one = "Executioner/num_steps=1";
                vec!["--n-threads=1", "-i", file, one, "--repeat-assembly", n]
            };
            let r = per(&ours, repeat("2"), repeat("12"))?;
            println!(
                "| {element} | {count} | {} | {:.1} | {:.1} | {:.1} | {:.1} |",
                if ad {
                    "nonlinear, AD"
                } else {
                    "linear, hand-written in MOOSE"
                },
                1e3 * m.seconds,
                1e3 * r.seconds,
                m.seconds / r.seconds,
                m.instructions / r.instructions
            );
        }
    }
    println!("\nWhole runs with the nonlinear physics, 5 time steps, one thread\n");
    println!("| Element | Elements | MOOSE with LU, s | MOOSE with BoomerAMG, s | moose-rs, s |");
    println!("|---|---:|---:|---:|---:|");
    for (element, n, count) in [
        ("QUAD4", 100, 10_000),
        ("HEX8", 16, 4_096),
        ("HEX8", 30, 27_000),
    ] {
        let solver = "solve_type=NEWTON\nnl_rel_tol=1e-8\nnl_abs_tol=1e-10";
        std::fs::write(dir.join(file), input(element, n, true, solver))?;
        let five = "Executioner/num_steps=5";
        // PETSc's own factorisation takes minutes for the largest case
        let lu = if count > 20_000 {
            "not run".to_owned()
        } else {
            let lu = cost(&dir, &moose, &["-i", file, five, "-pc_type", "lu"], runs)?;
            format!("{:.2}", lu.seconds)
        };
        let amg = [
            "-i",
            file,
            five,
            "-pc_type",
            "hypre",
            "-pc_hypre_type",
            "boomeramg",
        ];
        let amg = cost(&dir, &moose, &amg, runs)?;
        let r = cost(&dir, &ours, &["--n-threads=1", "-i", file, five], runs)?;
        println!(
            "| {element} | {count} | {lu} | {:.2} | {:.2} |",
            amg.seconds, r.seconds
        );
    }
    Ok(())
}
