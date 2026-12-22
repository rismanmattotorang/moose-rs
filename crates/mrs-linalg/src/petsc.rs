// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Nonlinear systems solved by SNES of PETSc, in the set-up that libMesh and MOOSE give it. Runs
//! in one process.

use crate::Csr;
use mrs_core::{Error, Result};
use mrs_petsc_sys::*;
use std::ffi::{CStr, CString, c_int, c_void};
use std::ptr::{null, null_mut};
use std::sync::{Mutex, PoisonError};

/// What the convergence test says about an iterate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    Iterating,
    Converged,
    Diverged,
}

/// State of the iteration, for the convergence test.
#[derive(Clone, Copy, Debug)]
pub struct Iterate {
    pub iteration: usize,
    /// Norms of the solution, of its last change and of the residual.
    pub x: f64,
    pub step: f64,
    pub residual: f64,
    /// Residuals evaluated so far, without those for products with the Jacobian.
    pub evaluations: usize,
}

/// A system of equations `residual(x) = 0`.
pub trait Nonlinear {
    fn residual(&mut self, x: &[f64], r: &mut [f64]) -> Result<()>;
    /// Fills the values of `j`, which has the pattern given to [`solve`].
    fn jacobian(&mut self, x: &[f64], j: &mut Csr) -> Result<()>;
    fn judge(&mut self, i: Iterate) -> Result<Verdict>;
    /// May change the iterate `new = x - step`, and tells whether it did.
    fn updated(&mut self, _x: &[f64], _step: &[f64], _new: &mut [f64]) -> bool {
        false
    }
    /// Called with every residual norm of the nonlinear and of the linear iteration.
    fn nonlinear(&mut self, iteration: usize, norm: f64);
    fn linear(&mut self, iteration: usize, norm: f64);
}

#[derive(Clone, Debug)]
pub struct Settings<'a> {
    /// Names with their dash, and values. Later ones replace earlier ones.
    pub options: &'a [(String, Option<String>)],
    pub linear_tolerance: f64,
    pub linear_absolute_tolerance: f64,
    pub linear_iterations: usize,
    pub iterations: usize,
    pub evaluations: usize,
    /// Preconditions from the left, from the right, or on both sides.
    pub side: Option<i32>,
    /// `KSPNormType` of the linear convergence test.
    pub norm: i32,
}

#[derive(Clone, Copy, Debug)]
pub struct Solved {
    pub converged: bool,
    /// `SNESConvergedReason`
    pub reason: i32,
    pub iterations: usize,
    pub linear_iterations: usize,
}

/// PETSc is started once, and its option table is global.
static STARTED: Mutex<bool> = Mutex::new(false);

fn check(code: PetscErrorCode) -> Result<()> {
    if code == 0 {
        return Ok(());
    }
    let mut text = null();
    // SAFETY: the function writes a pointer to a constant text or null.
    let said = unsafe { PetscErrorMessage(code, &mut text, null_mut()) };
    let text = if said == 0 && !text.is_null() {
        // SAFETY: not null, and PETSc's table of messages is constant and ends each with a zero.
        unsafe { CStr::from_ptr(text) }.to_string_lossy()
    } else {
        "unknown error".into()
    };
    Err(Error::solve(format!("PETSc error {code}: {text}")))
}

/// Calls a PETSc function and returns its error.
macro_rules! call {
    ($e:expr) => {
        check(unsafe { $e })
    };
}

fn start(started: &mut bool) -> Result<()> {
    if !*started {
        // SAFETY: called once, under the lock of `STARTED`. The handler is one of PETSc's own; it
        // returns errors to the caller instead of printing a trace.
        call!(PetscInitializeNoArguments())?;
        call!(PetscPushErrorHandler(
            Some(PetscReturnErrorHandler),
            null_mut()
        ))?;
        *started = true;
    }
    Ok(())
}

fn int(n: usize) -> Result<PetscInt> {
    PetscInt::try_from(n)
        .map_err(|_| Error::solve("the system is too large for the integers of this PETSc"))
}

/// Objects of one solve, released in the end.
struct Objects {
    snes: SNES,
    /// Only if it does not belong to `snes`.
    ksp: KSP,
    x: Vec,
    r: Vec,
    jac: Mat,
    /// Preconditions in place of `jac`.
    prec: Mat,
}
impl Objects {
    fn none() -> Self {
        Self {
            snes: null_mut(),
            ksp: null_mut(),
            x: null_mut(),
            r: null_mut(),
            jac: null_mut(),
            prec: null_mut(),
        }
    }
}
impl Drop for Objects {
    fn drop(&mut self) {
        // SAFETY: every field is null, which these functions accept, or an object that was
        // created here and is destroyed once. Errors cannot be reported from here.
        unsafe {
            SNESDestroy(&mut self.snes);
            KSPDestroy(&mut self.ksp);
            VecDestroy(&mut self.x);
            VecDestroy(&mut self.r);
            MatDestroy(&mut self.jac);
            MatDestroy(&mut self.prec);
        }
    }
}

/// What the callbacks need. PETSc holds a pointer to it during the solve.
struct Context<'a> {
    problem: &'a mut dyn Nonlinear,
    values: Csr,
    ptr: Vec64,
    cols: Vec64,
    /// The first error of a callback.
    failure: Option<Error>,
}
type Vec64 = std::vec::Vec<PetscInt>;

impl Context<'_> {
    /// Keeps the error and gives PETSc a code for it.
    fn code(&mut self, r: Result<()>) -> PetscErrorCode {
        match r {
            Ok(()) => 0,
            Err(e) => {
                self.failure.get_or_insert(e);
                PETSC_ERR_USER
            }
        }
    }
    fn residual(&mut self, x: Vec, r: Vec) -> Result<()> {
        let n = self.values.n();
        with_read(x, n, |x| with_write(r, n, |r| self.problem.residual(x, r)))
    }
    fn jacobian(&mut self, x: Vec, a: Mat, p: Mat) -> Result<()> {
        let n = self.values.n();
        with_read(x, n, |x| self.problem.jacobian(x, &mut self.values))?;
        for i in 0..n {
            let (from, to) = (self.values.ptr[i], self.values.ptr[i + 1]);
            // SAFETY: `p` is the matrix given by PETSc; the arrays hold `to - from` entries and
            // are only read during the call.
            call!(MatSetValues(
                p,
                1,
                &self.ptr[i],
                self.ptr[n + 1 + i],
                self.cols[from..to].as_ptr(),
                self.values.val[from..to].as_ptr(),
                INSERT_VALUES,
            ))?;
        }
        for m in if a == p { vec![p] } else { vec![p, a] } {
            // SAFETY: a matrix given by PETSc.
            call!(MatAssemblyBegin(m, MAT_FINAL_ASSEMBLY))?;
            call!(MatAssemblyEnd(m, MAT_FINAL_ASSEMBLY))?;
        }
        Ok(())
    }
}

/// Lends the entries of a vector of length `n`.
fn with_read(v: Vec, n: usize, f: impl FnOnce(&[f64]) -> Result<()>) -> Result<()> {
    let mut a = null();
    // SAFETY: `v` is a sequential vector that PETSc made with the length of the system.
    call!(VecGetArrayRead(v, &mut a))?;
    // SAFETY: `a` points to the `n` entries of `v`, which nobody writes until they are given back.
    let out = f(unsafe { slice(a, n) });
    // SAFETY: gives back what was taken above.
    call!(VecRestoreArrayRead(v, &mut a))?;
    out
}

fn with_write(v: Vec, n: usize, f: impl FnOnce(&mut [f64]) -> Result<()>) -> Result<()> {
    let mut a = null_mut();
    // SAFETY: as in `with_read`.
    call!(VecGetArray(v, &mut a))?;
    let out = if n == 0 {
        f(&mut [])
    } else {
        // SAFETY: `a` points to the `n` entries of `v`. PETSc never gives one vector as both
        // argument and result of a function, so nothing else refers to them.
        f(unsafe { std::slice::from_raw_parts_mut(a, n) })
    };
    // SAFETY: gives back what was taken above.
    call!(VecRestoreArray(v, &mut a))?;
    out
}

/// # Safety
/// `a` points to `n` entries that stay unchanged for `'a`, or `n` is zero.
unsafe fn slice<'a>(a: *const f64, n: usize) -> &'a [f64] {
    if n == 0 {
        return &[];
    }
    // SAFETY: by the contract of this function.
    unsafe { std::slice::from_raw_parts(a, n) }
}

/// The context behind the pointer that PETSc hands to a callback.
///
/// # Safety
/// `ctx` is the pointer given to PETSc in [`solve`], and no other reference to the context lives.
unsafe fn context<'a>(ctx: *mut c_void) -> &'a mut Context<'a> {
    // SAFETY: PETSc calls back only during `SNESSolve`, on the thread that called it, while
    // `solve` does not touch the context, and one callback ends before the next begins.
    unsafe { &mut *ctx.cast::<Context<'a>>() }
}

unsafe extern "C" fn residual(_: SNES, x: Vec, r: Vec, ctx: *mut c_void) -> PetscErrorCode {
    // SAFETY: registered with the context of `solve`.
    let c = unsafe { context(ctx) };
    let done = c.residual(x, r);
    c.code(done)
}
unsafe extern "C" fn product_residual(ctx: *mut c_void, x: Vec, r: Vec) -> PetscErrorCode {
    // SAFETY: registered with the context of `solve`.
    let c = unsafe { context(ctx) };
    let done = c.residual(x, r);
    c.code(done)
}
unsafe extern "C" fn jacobian(_: SNES, x: Vec, a: Mat, p: Mat, ctx: *mut c_void) -> PetscErrorCode {
    // SAFETY: registered with the context of `solve`.
    let c = unsafe { context(ctx) };
    let done = c.jacobian(x, a, p);
    c.code(done)
}
unsafe extern "C" fn updated(
    _: SNESLineSearch,
    x: Vec,
    step: Vec,
    new: Vec,
    _: *mut PetscBool,
    changed: *mut PetscBool,
    ctx: *mut c_void,
) -> PetscErrorCode {
    // SAFETY: registered with the context of `solve`.
    let c = unsafe { context(ctx) };
    let n = c.values.n();
    let done = with_read(x, n, |x| {
        with_read(step, n, |step| {
            with_write(new, n, |new| {
                let yes = c.problem.updated(x, step, new);
                // SAFETY: PETSc gives a valid place for the answer.
                unsafe { *changed = if yes { PETSC_TRUE } else { PETSC_FALSE } };
                Ok(())
            })
        })
    });
    c.code(done)
}
unsafe extern "C" fn judge(
    s: SNES,
    it: PetscInt,
    x: f64,
    step: f64,
    residual: f64,
    reason: *mut c_int,
    ctx: *mut c_void,
) -> PetscErrorCode {
    // SAFETY: registered with the context of `solve`.
    let c = unsafe { context(ctx) };
    let mut n = 0;
    // SAFETY: `s` is the solver that calls.
    let verdict = call!(SNESGetNumberFunctionEvals(s, &mut n)).and_then(|()| {
        c.problem.judge(Iterate {
            iteration: it as usize,
            x,
            step,
            residual,
            evaluations: n as usize,
        })
    });
    let done = verdict.map(|v| {
        // SAFETY: PETSc gives a valid place for the answer.
        unsafe {
            *reason = match v {
                Verdict::Iterating => SNES_CONVERGED_ITERATING,
                Verdict::Converged => SNES_CONVERGED_USER,
                Verdict::Diverged => SNES_DIVERGED_USER,
            }
        }
    });
    c.code(done)
}
unsafe extern "C" fn nonlinear(_: SNES, it: PetscInt, r: f64, ctx: *mut c_void) -> PetscErrorCode {
    flush();
    // SAFETY: registered with the context of `solve`.
    unsafe { context(ctx) }.problem.nonlinear(it as usize, r);
    0
}
unsafe extern "C" fn linear(_: KSP, it: PetscInt, r: f64, ctx: *mut c_void) -> PetscErrorCode {
    // SAFETY: registered with the context of `solve`.
    unsafe { context(ctx) }.problem.linear(it as usize, r);
    0
}

/// Brings what PETSc printed in order with what Rust prints.
fn flush() {
    // SAFETY: a null stream stands for all streams.
    unsafe { fflush(null_mut()) };
}

/// Replaces the global table of options; the caller holds the lock of `STARTED`.
fn set_options(options: &[(String, Option<String>)]) -> Result<()> {
    // SAFETY: a null table is the global one, which nobody else uses under the lock.
    call!(PetscOptionsClear(null_mut()))?;
    let text = |s: &str| {
        CString::new(s).map_err(|_| Error::input("a PETSc option contains a zero character"))
    };
    for (name, value) in options {
        let name = text(name)?;
        let value = value.as_deref().map(text).transpose()?;
        let v = value.as_ref().map_or(null(), |v| v.as_ptr());
        // SAFETY: both texts live until the end of the call, which copies them.
        call!(PetscOptionsSetValue(null_mut(), name.as_ptr(), v))?;
    }
    Ok(())
}

/// Makes an assembled matrix with the entries of `a`.
fn matrix(a: &Csr, to: &mut Mat) -> Result<()> {
    let n = a.n();
    let row = |i: usize| int(a.ptr[i + 1] - a.ptr[i]);
    let in_row = (0..n).map(row).collect::<Result<Vec64>>()?;
    let cols = (a.col.iter())
        .map(|&c| int(c as usize))
        .collect::<Result<Vec64>>()?;
    let size = int(n)?;
    // SAFETY: the library was started; `in_row` holds one length for each row.
    call!(MatCreateSeqAIJ(
        PETSC_COMM_WORLD,
        size,
        size,
        0,
        in_row.as_ptr(),
        to
    ))?;
    for i in 0..n {
        let (from, end) = (a.ptr[i], a.ptr[i + 1]);
        // SAFETY: the arrays hold `in_row[i]` entries and are only read during the call.
        call!(MatSetValues(
            *to,
            1,
            &int(i)?,
            in_row[i],
            cols[from..end].as_ptr(),
            a.val[from..end].as_ptr(),
            INSERT_VALUES,
        ))?;
    }
    // SAFETY: the matrix made above.
    call!(MatAssemblyBegin(*to, MAT_FINAL_ASSEMBLY))?;
    call!(MatAssemblyEnd(*to, MAT_FINAL_ASSEMBLY))
}

/// Solves `a x = b` by KSP from the initial guess `x`, and gives the number of iterations and
/// whether they converged. With `diagonal`, division by these numbers is the preconditioner.
pub fn solve_linear(
    a: &Csr,
    diagonal: Option<&[f64]>,
    b: &[f64],
    x: &mut [f64],
    s: &Settings<'_>,
) -> Result<(usize, bool)> {
    let mut started = STARTED.lock().unwrap_or_else(PoisonError::into_inner);
    start(&mut started)?;
    set_options(s.options)?;
    let n = a.n();
    let size = int(n)?;
    let mut o = Objects::none();
    matrix(a, &mut o.jac)?;
    let mut prec = o.jac;
    if let Some(d) = diagonal {
        let mut m = Csr::from_pattern((0..=n).collect(), (0..n as u32).collect());
        m.val.copy_from_slice(d);
        matrix(&m, &mut o.prec)?;
        prec = o.prec;
    }
    // SAFETY: the library was started, so its communicator is valid. All objects are created
    // before their use and live in `o`.
    call!(VecCreateSeq(PETSC_COMM_WORLD, size, &mut o.x))?;
    call!(VecCreateSeq(PETSC_COMM_WORLD, size, &mut o.r))?;
    for (v, from) in [(o.x, &*x), (o.r, b)] {
        with_write(v, n, |v| {
            v.copy_from_slice(from);
            Ok(())
        })?;
    }
    call!(KSPCreate(PETSC_COMM_WORLD, &mut o.ksp))?;
    call!(KSPSetOperators(o.ksp, o.jac, prec))?;
    if let Some(side) = s.side {
        call!(KSPSetPCSide(o.ksp, side))?;
    }
    call!(KSPSetNormType(o.ksp, s.norm))?;
    if diagonal.is_some() {
        let mut pc = null_mut();
        call!(KSPGetPC(o.ksp, &mut pc))?;
        call!(PCSetType(pc, c"jacobi".as_ptr()))?;
    }
    call!(KSPSetInitialGuessNonzero(o.ksp, PETSC_TRUE))?;
    call!(KSPSetFromOptions(o.ksp))?;
    call!(KSPSetTolerances(
        o.ksp,
        s.linear_tolerance,
        s.linear_absolute_tolerance,
        1e100,
        int(s.linear_iterations)?,
    ))?;
    call!(KSPSolve(o.ksp, o.r, o.x))?;
    let (mut its, mut reason) = (0, 0);
    call!(KSPGetIterationNumber(o.ksp, &mut its))?;
    call!(KSPGetConvergedReason(o.ksp, &mut reason))?;
    flush();
    with_read(o.x, n, |v| {
        x.copy_from_slice(v);
        Ok(())
    })?;
    Ok((its as usize, reason >= 0))
}

/// Solves `problem` from the initial guess `x`, which becomes the last iterate.
pub fn solve(
    problem: &mut dyn Nonlinear,
    pattern: Csr,
    x: &mut [f64],
    s: &Settings<'_>,
) -> Result<Solved> {
    let mut started = STARTED.lock().unwrap_or_else(PoisonError::into_inner);
    start(&mut started)?;
    set_options(s.options)?;
    let n = pattern.n();
    let mut in_row = Vec64::with_capacity(n);
    for i in 0..n {
        in_row.push(int(pattern.ptr[i + 1] - pattern.ptr[i])?);
    }
    // row numbers, then row lengths, so that rows can be passed by address
    let mut ptr = (0..=n).map(int).collect::<Result<Vec64>>()?;
    ptr.extend(&in_row);
    let cols = (pattern.col.iter())
        .map(|&c| int(c as usize))
        .collect::<Result<Vec64>>()?;
    let mut ctx = Context {
        problem,
        values: pattern,
        ptr,
        cols,
        failure: None,
    };
    let c: *mut c_void = (&raw mut ctx).cast();
    let mut o = Objects::none();
    let size = int(n)?;
    let mut run = |o: &mut Objects| -> Result<Solved> {
        // SAFETY: the library was started, so its communicator is valid. All objects are created
        // before their use and live in `o`; the callbacks have the types that PETSc declares, and
        // `c` points to `ctx`, which outlives `o`.
        let comm = unsafe { PETSC_COMM_WORLD };
        call!(VecCreateSeq(comm, size, &mut o.x))?;
        call!(VecSetFromOptions(o.x))?;
        call!(VecCreateSeq(comm, size, &mut o.r))?;
        call!(VecSetFromOptions(o.r))?;
        call!(MatCreateSeqAIJ(
            comm,
            size,
            size,
            0,
            in_row.as_ptr(),
            &mut o.jac
        ))?;
        call!(MatSetOptionsPrefix(o.jac, c"nl0_".as_ptr()))?;
        call!(MatSetFromOptions(o.jac))?;
        with_write(o.x, n, |v| {
            v.copy_from_slice(x);
            Ok(())
        })?;
        call!(SNESCreate(comm, &mut o.snes))?;
        let snes = o.snes;
        call!(SNESSetFunction(snes, o.r, Some(residual), c))?;
        call!(SNESSetJacobian(snes, o.jac, o.jac, Some(jacobian), c))?;
        let mut ksp = null_mut();
        call!(SNESGetKSP(snes, &mut ksp))?;
        call!(KSPSetTolerances(
            ksp,
            s.linear_tolerance,
            s.linear_absolute_tolerance,
            1e100,
            int(s.linear_iterations)?,
        ))?;
        if let Some(side) = s.side {
            call!(KSPSetPCSide(ksp, side))?;
        }
        call!(KSPSetNormType(ksp, s.norm))?;
        call!(KSPMonitorSet(ksp, Some(linear), c, None))?;
        call!(SNESSetMaxLinearSolveFailures(snes, 1_000_000))?;
        call!(SNESSetConvergenceTest(snes, Some(judge), c, None))?;
        call!(SNESMonitorSet(snes, Some(nonlinear), c, None))?;
        // the other tolerances belong to the test of PETSc that `judge` replaces
        call!(SNESSetTolerances(
            snes,
            1e-50,
            1e-8,
            1e-8,
            int(s.iterations)?,
            int(s.evaluations)?,
        ))?;
        call!(SNESSetDivergenceTolerance(snes, -1.0))?;
        call!(SNESSetFromOptions(snes))?;
        call!(SNESSetSolution(snes, o.x))?;
        call!(SNESSetUp(snes))?;
        let mut search = null_mut();
        call!(SNESGetLineSearch(snes, &mut search))?;
        call!(SNESLineSearchSetPostCheck(search, Some(updated), c))?;
        let (mut a, mut p) = (null_mut(), null_mut());
        call!(SNESGetJacobian(
            snes,
            &mut a,
            &mut p,
            null_mut(),
            null_mut()
        ))?;
        // both do nothing for an assembled matrix
        call!(MatMFFDSetFunction(a, Some(product_residual), c))?;
        call!(MatSNESMFSetReuseBase(a, PETSC_TRUE))?;
        call!(SNESSolve(snes, null_mut(), o.x))?;
        let (mut reason, mut its, mut linear_its) = (0, 0, 0);
        call!(SNESGetConvergedReason(snes, &mut reason))?;
        call!(SNESGetIterationNumber(snes, &mut its))?;
        call!(SNESGetLinearSolveIterations(snes, &mut linear_its))?;
        with_read(o.x, n, |v| {
            x.copy_from_slice(v);
            Ok(())
        })?;
        Ok(Solved {
            converged: reason >= 0,
            reason,
            iterations: its as usize,
            linear_iterations: linear_its as usize,
        })
    };
    let done = run(&mut o);
    flush();
    drop(o);
    match ctx.failure {
        Some(e) => Err(e),
        None => done,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `x_i^3 + 4 x_i - x_(i-1) - x_(i+1) = b_i`
    struct Chain {
        b: std::vec::Vec<f64>,
        norms: std::vec::Vec<f64>,
        linear: usize,
        fail: bool,
    }
    impl Nonlinear for Chain {
        fn residual(&mut self, x: &[f64], r: &mut [f64]) -> Result<()> {
            if self.fail {
                return Err(Error::solve("told to fail"));
            }
            let at = |i: usize| x.get(i).copied().unwrap_or(0.0);
            for i in 0..x.len() {
                let sides = at(i.wrapping_sub(1)) + at(i + 1);
                r[i] = x[i].powi(3) + 4.0 * x[i] - sides - self.b[i];
            }
            Ok(())
        }
        fn jacobian(&mut self, x: &[f64], j: &mut Csr) -> Result<()> {
            for i in 0..x.len() {
                for k in j.ptr[i]..j.ptr[i + 1] {
                    let diagonal = j.col[k] as usize == i;
                    j.val[k] = if diagonal {
                        3.0 * x[i] * x[i] + 4.0
                    } else {
                        -1.0
                    };
                }
            }
            Ok(())
        }
        fn judge(&mut self, i: Iterate) -> Result<Verdict> {
            Ok(if i.residual < 1e-10 {
                Verdict::Converged
            } else {
                Verdict::Iterating
            })
        }
        fn nonlinear(&mut self, _: usize, norm: f64) {
            self.norms.push(norm);
        }
        fn linear(&mut self, _: usize, _: f64) {
            self.linear += 1;
        }
    }

    fn chain(n: usize) -> (Chain, Csr, std::vec::Vec<f64>) {
        let (mut ptr, mut col) = (vec![0], std::vec::Vec::new());
        for i in 0..n {
            col.extend((i.saturating_sub(1)..(i + 2).min(n)).map(|c| c as u32));
            ptr.push(col.len());
        }
        let exact: std::vec::Vec<f64> = (0..n).map(|i| (i as f64).sin()).collect();
        let mut c = Chain {
            b: vec![0.0; n],
            norms: vec![],
            linear: 0,
            fail: false,
        };
        let mut b = vec![0.0; n];
        c.residual(&exact, &mut b).expect("defined");
        c.b = b;
        (c, Csr::from_pattern(ptr, col), exact)
    }

    fn settings(options: &[(String, Option<String>)]) -> Settings<'_> {
        Settings {
            options,
            linear_tolerance: 1e-5,
            linear_absolute_tolerance: 1e-50,
            linear_iterations: 1000,
            iterations: 50,
            evaluations: 10000,
            side: None,
            norm: KSP_NORM_UNPRECONDITIONED,
        }
    }

    #[test]
    fn solves_with_a_matrix_and_with_products() {
        for option in [
            "-snes_mf_operator",
            "-snes_mf",
            "-ksp_error_if_not_converged",
        ] {
            let (mut c, pattern, exact) = chain(40);
            let mut x = vec![0.0; 40];
            let o = [(option.to_string(), None)];
            let done = solve(&mut c, pattern, &mut x, &settings(&o)).expect("solves");
            assert!(done.converged && done.iterations + 1 == c.norms.len());
            assert!(done.linear_iterations > 0 && c.linear > done.linear_iterations);
            for (a, b) in x.iter().zip(&exact) {
                assert!((a - b).abs() < 1e-9, "{option}: {a} {b}");
            }
        }
    }

    #[test]
    fn solves_linear_systems() {
        let (mut c, mut a, exact) = chain(30);
        c.jacobian(&exact, &mut a).expect("defined");
        let mut b = vec![0.0; 30];
        a.mul(&exact, &mut b);
        let mut s = settings(&[]);
        s.linear_tolerance = 1e-12;
        for d in [None, Some(&[4.0; 30][..])] {
            let mut x = vec![0.0; 30];
            let (its, converged) = solve_linear(&a, d, &b, &mut x, &s).expect("solves");
            assert!(converged && its > 0);
            assert!(x.iter().zip(&exact).all(|(a, b)| (a - b).abs() < 1e-9));
        }
    }

    #[test]
    fn errors_come_back() {
        let (mut c, pattern, _) = chain(5);
        c.fail = true;
        let e = solve(&mut c, pattern, &mut [0.0; 5], &settings(&[])).expect_err("fails");
        assert!(e.to_string().contains("told to fail"));
        // the library can be used afterwards
        let (mut c, pattern, _) = chain(5);
        let done = solve(&mut c, pattern.clone(), &mut [0.0; 5], &settings(&[]));
        assert!(done.expect("solves").converged);
        let o = [("-pc_type".to_string(), Some("no_such_type".to_string()))];
        let e = solve(&mut c, pattern, &mut [0.0; 5], &settings(&o)).expect_err("fails");
        assert!(e.to_string().contains("PETSc error"), "{e}");
    }
}
