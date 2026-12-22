//! Development tasks: corpus index, bundle planner, registry scan, parity, oracle build.

mod bench;
mod corpus;
mod parity;
mod plan;
mod registry;
mod system;

use std::path::PathBuf;
use std::process::ExitCode;

pub type Res<T> = Result<T, Box<dyn std::error::Error>>;

pub fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .canonicalize()
        .unwrap_or_else(|_| ".".into())
}

/// Upstream sources: `$MOOSE_DIR`, or the pinned clone in `vendors/moose`.
pub fn moose() -> PathBuf {
    std::env::var_os("MOOSE_DIR").map_or_else(|| root().join("vendors/moose"), PathBuf::from)
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let words: Vec<&str> = args.iter().map(String::as_str).collect();
    let result = match words.as_slice() {
        ["corpus", "index"] => corpus::index(),
        ["corpus", "roundtrip"] => corpus::roundtrip(),
        ["corpus", "compare-hit", hit] => corpus::compare_with_upstream(hit),
        ["registry", "scan"] => registry::scan(),
        ["parity", "schema", upstream @ .., ours] if !upstream.is_empty() => {
            parity::schema(upstream, ours)
        }
        ["parity", "system", dirs @ ..] => system::compare(dirs),
        ["parity", reports @ ..] => parity::track(reports),
        ["plan", rest @ ..] => plan::plan(rest),
        ["bench", rest @ ..] => bench::bench(rest),
        ["oracle", "build", stages @ ..] => {
            run(std::process::Command::new(root().join("scripts/oracle-build.sh")).args(stages))
        }
        _ => {
            eprintln!(
                "usage: cargo xtask <task>\n\n\
                 corpus index            index all upstream specs and inputs\n\
                 corpus roundtrip        parse, render and re-parse every upstream input\n\
                 corpus compare-hit BIN  compare rendering with upstream's `hit format`\n\
                 registry scan           regenerate the table of upstream object names\n\
                 parity REPORT..         write docs/PARITY.md from runner reports; fail on new failures\n\
                 parity schema UP... OURS  compare `moose_test-opt --json` with `moose-rs --json`\n\
                 parity system DIR..     compare residuals and Jacobians with the reference build\n\
                 plan [--top N]          rank the next port bundles\n\
                 bench [RUNS]            time the assembly and whole runs against the reference build\n\
                 oracle build [stage..]  build the pinned upstream MOOSE into ./oracle"
            );
            return ExitCode::from(2);
        }
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("xtask: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run(cmd: &mut std::process::Command) -> Res<()> {
    let status = cmd.status()?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("{cmd:?} failed: {status}").into())
    }
}
