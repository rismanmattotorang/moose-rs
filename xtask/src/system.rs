//! Comparison of the first assembled system with the reference build of MOOSE (tolerance
//! classes T2 and T3 of `SPECS.md` §12).

use crate::{Res, moose, root};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::process::Command;

/// Largest accepted difference relative to the sum of absolute summands (T2).
const LIMIT: f64 = 1e-12;

/// Largest accepted entry, relative to the largest summand of the system, where all summands are
/// exactly zero here. MOOSE finds the points of a side in the neighbouring element by inverting
/// the map, so its shape functions that vanish there have values of the order of the rounding.
const ZERO: f64 = 1e-14;

/// Largest accepted difference of derivatives across gaps, relative to the largest of them. Here
/// they are the action of the terms at gaps, which the program takes by differences.
const ACROSS: f64 = 1e-6;

type Entries = HashMap<(u32, u32), f64>;

/// First matrix or vector in a PETSc binary file; vectors use column 0.
fn petsc(file: &Path) -> Res<Entries> {
    let b = std::fs::read(file)?;
    let int = |i: usize| -> Res<i32> {
        let s = b.get(4 * i..4 * i + 4).ok_or("file too short")?;
        Ok(i32::from_be_bytes(s.try_into()?))
    };
    let real = |at: usize| -> Res<f64> {
        let s = b.get(at..at + 8).ok_or("file too short")?;
        Ok(f64::from_be_bytes(s.try_into()?))
    };
    let mut out = Entries::new();
    match int(0)? {
        1_211_214 => {
            for i in 0..int(1)? as usize {
                out.insert((i as u32, 0), real(8 + 8 * i)?);
            }
        }
        1_211_216 => {
            let (rows, nz) = (int(1)? as usize, int(3)? as usize);
            let mut k = 0;
            for r in 0..rows {
                for _ in 0..int(4 + r)? {
                    let c = int(4 + rows + k)? as u32;
                    out.insert((r as u32, c), real(4 * (4 + rows + nz) + 8 * k)?);
                    k += 1;
                }
            }
        }
        n => return Err(format!("unknown PETSc object {n}").into()),
    }
    Ok(out)
}

/// Removes the unknowns that MOOSE keeps with an equation `u_i = sum c_j u_j`, as it does for
/// periodic boundaries; here they do not exist.
fn condense(r: &mut Entries, j: &mut Entries) {
    let mut rows: BTreeMap<u32, Vec<(u32, f64)>> = BTreeMap::new();
    for (&(i, k), &v) in j.iter().filter(|e| *e.1 != 0.0) {
        rows.entry(i).or_default().push((k, v));
    }
    let mut tied = BTreeMap::new();
    for (i, row) in &rows {
        let sum: f64 = row.iter().map(|e| e.1).sum();
        let shape = row
            .iter()
            .all(|&(k, v)| if k == *i { v == 1.0 } else { v < 1e-9 });
        let master = row.iter().find(|e| e.1 < -0.5);
        if let (true, true, Some(m)) = (shape, sum.abs() < 1e-9, master) {
            tied.insert(*i, m.0);
        }
    }
    // an unknown takes the place of the first one tied to it, as here
    let mut place: BTreeMap<u32, u32> = (0..r.len() as u32).map(|i| (i, i)).collect();
    for (&i, &m) in &tied {
        let p = place[&m].min(i);
        place.insert(m, p);
    }
    place.retain(|i, _| !tied.contains_key(i));
    let mut order: Vec<(u32, u32)> = place.into_iter().map(|(i, p)| (p, i)).collect();
    order.sort_unstable();
    let to: HashMap<u32, u32> = order.iter().zip(0..).map(|(&(_, i), n)| (i, n)).collect();
    let new = |i: u32| to.get(&i).copied();
    *r = (r.iter())
        .filter_map(|(k, v)| Some(((new(k.0)?, 0), *v)))
        .collect();
    *j = (j.iter())
        .filter_map(|(k, v)| Some(((new(k.0)?, new(k.1)?), *v)))
        .collect();
}

/// Largest difference relative to the scale of the entry, and where it is. `rounding` is set
/// when an entry without summands here was accepted by [`ZERO`].
fn worst(
    ours: &HashMap<(u32, u32), (f64, f64)>,
    theirs: &Entries,
    rounding: &mut bool,
) -> (f64, String) {
    let largest = ours.values().fold(0.0, |m: f64, v| m.max(v.1));
    let mut top = (0.0, String::new());
    let mut see = |k: (u32, u32), a: f64, s: f64, b: f64| {
        let d = (a - b).abs();
        if s == 0.0 && d > 0.0 && d <= ZERO * largest {
            *rounding = true;
            return;
        }
        let q = if d == 0.0 { 0.0 } else { d / s };
        if q > top.0 || q.is_nan() {
            top = (q, format!("({}, {}): {a:e} here, {b:e} in MOOSE", k.0, k.1));
        }
    };
    for (&k, &(a, s)) in ours {
        see(k, a, s, theirs.get(&k).copied().unwrap_or(0.0));
    }
    for (&k, &b) in theirs.iter().filter(|(k, _)| !ours.contains_key(k)) {
        see(k, 0.0, 0.0, b);
    }
    top
}

/// Compares the derivatives across gaps and takes them out of the matrix of MOOSE. Those between
/// unknowns that are coupled within the elements too are subtracted, and checked with the rest.
/// The flag tells whether MOOSE leaves some out, which is not a difference.
fn beyond(
    across: &Entries,
    ours: &HashMap<(u32, u32), (f64, f64)>,
    theirs: &mut Entries,
) -> Option<(f64, String, bool)> {
    if across.is_empty() {
        return None;
    }
    let largest = across.values().fold(0.0, |m: f64, v| m.max(v.abs()));
    let mut top = (0.0, String::new());
    let mut lacks = false;
    let mut keys: Vec<(u32, u32)> = across.keys().copied().collect();
    let only = |k: &&(u32, u32)| !ours.contains_key(k) && !across.contains_key(k);
    keys.extend(theirs.keys().filter(only));
    for k in keys {
        let near = ours.get(&k).map(|v| v.0);
        let b = theirs.remove(&k).unwrap_or(0.0);
        let a = across.get(&k).copied().unwrap_or(0.0) + near.unwrap_or(0.0);
        let q = (a - b).abs() / largest;
        // what is left of a large entry of the elements has its rounding
        let none = (b - near.unwrap_or(0.0)).abs() <= ACROSS * largest + LIMIT * b.abs();
        if q > ACROSS && none {
            lacks = true;
            if let Some(near) = near {
                theirs.insert(k, near);
            }
            continue;
        }
        if q > top.0 || q.is_nan() {
            top = (q, format!("({}, {}): {a:e} here, {b:e} in MOOSE", k.0, k.1));
        }
        if let Some(near) = near {
            theirs.insert(k, near);
        }
    }
    Some((top.0, top.1, lacks))
}

fn norms(text: &str) -> Vec<f64> {
    text.lines()
        .filter_map(|l| l.split_once(" Nonlinear |R| = "))
        .filter_map(|(_, v)| {
            let v: String = v.replace("\u{1b}[32m", "").replace("\u{1b}[33m", "");
            let v = v.replace("\u{1b}[31m", "").replace("\u{1b}[39m", "");
            v.trim().parse().ok()
        })
        .collect()
}

/// Runs the passing tests of some directories (reports in `target/reports`) with both programs.
pub fn compare(dirs: &[&str]) -> Res<()> {
    let target = std::env::var_os("CARGO_TARGET_DIR").map_or(root().join("target"), PathBuf::from);
    let ours_bin = target.join("release/moose-rs");
    let work = root().join("target/system");
    let (mut same, mut history, mut seen) = (0, 0, Vec::new());
    let (mut differ, mut skipped, mut other) = (Vec::new(), Vec::new(), Vec::new());
    let (mut top, mut zeros) = (0.0f64, 0);
    let (mut gaps, mut left, mut beyond) = (0, 0, Vec::new());
    for dir in dirs {
        let text = std::fs::read_to_string(root().join(format!(
            "target/reports/{}.json",
            dir.trim_start_matches("modules/")
        )))?;
        let report: Vec<serde_json::Value> = serde_json::from_str(&text)?;
        for r in &report {
            let name = r["name"].as_str().unwrap_or_default();
            let tester = r["tester"].as_str().unwrap_or_default();
            if r["status"] != "passed" || !["Exodiff", "CSVDiff"].contains(&tester) {
                continue;
            }
            let (place, case) = name.split_once('.').ok_or("bad test name")?;
            let (from, moose_bin) = located(place);
            let spec = mrs_hit::parse_file(&from.join("tests"))?;
            let list = mrs_test::cases(&spec);
            let c = list.iter().find(|c| c.name == case).ok_or("no such case")?;
            let key = (place.to_string(), c.get("input").map(str::to_string));
            let args = c.get("cli_args").unwrap_or("").to_string();
            if seen.contains(&(key.clone(), args.clone())) {
                continue;
            }
            seen.push((key, args.clone()));
            let to = work.join(place);
            if !to.is_dir() {
                std::fs::create_dir_all(to.parent().unwrap_or(&work))?;
                crate::run(Command::new("cp").arg("-R").arg(&from).arg(&to))?;
                // some inputs include a file of the directory above
                let above = from.parent().unwrap_or(&from).read_dir()?;
                for f in above.flatten().map(|f| f.path()) {
                    if f.extension().is_some_and(|e| e == "i") {
                        let name = f.file_name().unwrap_or_default();
                        std::fs::copy(&f, to.with_file_name(name))?;
                    }
                }
            }
            let input = c.get("input").unwrap_or("").trim().to_string();
            match one(
                &to,
                &input,
                &mrs_test::shell_words(&args),
                &ours_bin,
                &moose_bin,
            )
            .unwrap_or_else(|e| Outcome::Skipped(e.to_string()))
            {
                Outcome::Skipped(why) => skipped.push(format!("{name}: {why}")),
                Outcome::Compared {
                    r,
                    j,
                    norms,
                    rounding,
                    gap,
                } => {
                    if let Some((q, at, lacks)) = gap {
                        gaps += 1;
                        left += usize::from(lacks);
                        if q > ACROSS {
                            beyond.push(format!("{name}: {q:.1e} at {at}"));
                        }
                    }
                    let q = r.0.max(j.0);
                    if q <= LIMIT {
                        same += 1;
                        zeros += usize::from(rounding);
                        top = top.max(q);
                    } else {
                        let (what, w) = if r.0 > LIMIT {
                            ("residual", r)
                        } else {
                            ("Jacobian", j)
                        };
                        differ.push(format!("{name}: {what} {:.1e} at {}", w.0, w.1));
                    }
                    match norms {
                        None => history += 1,
                        Some(n) => other.push(format!("{name}: {n}")),
                    }
                }
            }
        }
    }
    for (what, l) in [
        ("DIFFERENT", &differ),
        ("ACROSS", &beyond),
        ("HISTORY", &other),
        ("skipped", &skipped),
    ] {
        l.iter().for_each(|d| println!("{what} {d}"));
    }
    println!(
        "{} of {gaps} systems with gaps agree there within {ACROSS:e} of the largest derivative, except that MOOSE leaves out derivatives in {left}",
        gaps - beyond.len()
    );
    println!(
        "{same} of {} first systems agree within {LIMIT:e} of the summand scale (largest {top:.1e}), \
         {zeros} of them with entries that are zero here and below {ZERO:e} of the largest summand in MOOSE; \
         {history} iteration histories agree; {} without a system to compare",
        same + differ.len(),
        skipped.len()
    );
    Ok(())
}

/// Directory of a spec by its name in the reports, and the MOOSE program that can run it.
fn located(place: &str) -> (PathBuf, PathBuf) {
    let built = root().join("oracle/moose");
    match place
        .strip_prefix("modules/")
        .and_then(|p| p.split_once('/'))
    {
        Some((module, rest)) => (
            moose().join(format!("modules/{module}/test/tests/{rest}")),
            built.join(format!("modules/{module}/{module}-opt")),
        ),
        None => (
            moose().join("test/tests").join(place),
            built.join("test/moose_test-opt"),
        ),
    }
}

enum Outcome {
    Compared {
        r: (f64, String),
        j: (f64, String),
        /// Difference of the residual norms over the iterations, if any.
        norms: Option<String>,
        rounding: bool,
        /// Largest difference of the derivatives across gaps, if there are any.
        gap: Option<(f64, String, bool)>,
    },
    Skipped(String),
}

fn one(dir: &Path, input: &str, args: &[String], ours: &Path, moose: &Path) -> Res<Outcome> {
    let inputs = mrs_test::shell_words(input);
    let mut kind = None;
    let mut preconditioned = false;
    for f in &inputs {
        let tree = mrs_hit::parse_file(&dir.join(f))?;
        kind = tree.str("Executioner/type").or(kind);
        preconditioned |= tree.find("Preconditioning").is_some();
    }
    let mut common = vec!["-i".to_string()];
    common.extend(inputs);
    common.extend(args.iter().cloned());
    if kind.as_deref() == Some("Transient") {
        common.push("Executioner/num_steps=1".into());
    }
    let files = ["ours.txt", "J.bin", "r.bin"].map(|f| dir.join(f));
    for f in files.iter().filter(|f| f.exists()) {
        std::fs::remove_file(f)?;
    }
    let a = Command::new(ours)
        .current_dir(dir)
        .args(&common)
        .args(["--allow-unused", "--dump-system", "ours.txt"])
        // scaled rows would hide which entry differs, and the factors come from the Jacobian
        .arg("Executioner/automatic_scaling=false")
        .output()?;
    if !files[0].exists() {
        return Ok(Outcome::Skipped("no solve".into()));
    }
    let mut m = Command::new(moose);
    // the build of PETSc with all direct solvers, see scripts/oracle-build.sh
    let full = root().join("oracle/moose/petsc/arch-full/lib");
    if full.is_dir() {
        m.env("DYLD_LIBRARY_PATH", &full)
            .env("LD_LIBRARY_PATH", &full);
    }
    m.current_dir(dir).args(&common).args([
        "--allow-unused",
        "Executioner/solve_type=NEWTON",
        "Executioner/automatic_scaling=false",
        "-ksp_view_mat",
        "binary:J.bin::append",
        "-ksp_view_rhs",
        "binary:r.bin::append",
        "-ksp_rtol",
        "1e-10",
    ]);
    if !preconditioned {
        m.args([
            "Preconditioning/cmp/type=SMP",
            "Preconditioning/cmp/full=true",
        ]);
    }
    let b = m.output()?;
    if !files[1].exists() || !files[2].exists() {
        return Ok(Outcome::Skipped("MOOSE did not write a system".into()));
    }
    if std::fs::metadata(&files[1])?.len() == 0 {
        let why = String::from_utf8_lossy(&b.stderr);
        let why = why.lines().find(|l| !l.trim().is_empty());
        let why = why.unwrap_or("MOOSE has no system to solve");
        return Ok(Outcome::Skipped(why.to_string()));
    }
    let (mut r, mut j) = (HashMap::new(), HashMap::new());
    let mut across = Entries::new();
    for l in std::fs::read_to_string(&files[0])?.lines() {
        let w: Vec<&str> = l.split(' ').collect();
        if w[0] == "r" {
            r.insert((w[1].parse()?, 0), (w[2].parse()?, w[3].parse()?));
        } else if w[0] == "c" {
            across.insert((w[1].parse()?, w[2].parse()?), w[3].parse::<f64>()?);
        } else {
            j.insert(
                (w[1].parse()?, w[2].parse()?),
                (w[3].parse()?, w[4].parse()?),
            );
        }
    }
    let text = |o: &std::process::Output| String::from_utf8_lossy(&o.stdout).into_owned();
    let (x, y) = (norms(&text(&a)), norms(&text(&b)));
    let mut diff = None;
    // round-off level residuals carry no information
    let floor = 1e-7 * x.first().copied().unwrap_or(0.0);
    for (k, (p, q)) in x.iter().zip(&y).enumerate().take(3) {
        if (p - q).abs() > 1e-5 * p.abs().max(q.abs()) && p.max(*q) > floor {
            diff = Some(format!("iteration {k}: |R| = {p:e} here, {q:e} in MOOSE"));
            break;
        }
    }
    let (mut r2, mut j2) = (petsc(&files[2])?, petsc(&files[1])?);
    if r2.len() > r.len() {
        condense(&mut r2, &mut j2);
    }
    let gap = beyond(&across, &j, &mut j2);
    let mut rounding = false;
    Ok(Outcome::Compared {
        gap,
        r: worst(&r, &r2, &mut rounding),
        j: worst(&j, &j2, &mut rounding),
        norms: diff,
        rounding,
    })
}
