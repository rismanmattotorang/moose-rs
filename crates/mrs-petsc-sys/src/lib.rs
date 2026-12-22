// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Declarations of the PETSc functions that `mrs-linalg` calls, written by hand from the headers
//! of PETSc 3.26. Enumerations are passed as C integers. The crate is empty without the feature
//! `link`; no other crate than `mrs-linalg` may use it.
#![cfg(feature = "link")]
#![allow(non_camel_case_types, non_snake_case)]

use std::ffi::{c_char, c_int, c_void};

pub type PetscErrorCode = c_int;
/// An enumeration in older versions. The size matters where PETSc takes the address of one.
#[cfg(petsc_enum_bool)]
mod boolean {
    pub type PetscBool = std::ffi::c_int;
    pub const PETSC_FALSE: PetscBool = 0;
    pub const PETSC_TRUE: PetscBool = 1;
}
#[cfg(not(petsc_enum_bool))]
mod boolean {
    pub type PetscBool = bool;
    pub const PETSC_FALSE: PetscBool = false;
    pub const PETSC_TRUE: PetscBool = true;
}
pub use boolean::{PETSC_FALSE, PETSC_TRUE, PetscBool};
#[cfg(petsc_int64)]
pub type PetscInt = i64;
#[cfg(not(petsc_int64))]
pub type PetscInt = i32;
#[cfg(petsc_mpi_int)]
pub type MPI_Comm = c_int;
#[cfg(not(petsc_mpi_int))]
pub type MPI_Comm = *mut c_void;

macro_rules! objects {
    ($($name:ident $tag:ident)*) => {$(
        #[repr(C)]
        pub struct $tag {
            _private: [u8; 0],
        }
        pub type $name = *mut $tag;
    )*};
}
objects! { PC _p_PC  Vec _p_Vec  Mat _p_Mat  SNES _p_SNES  KSP _p_KSP  SNESLineSearch _p_LineSearch  PetscOptions _n_PetscOptions }

pub const MAT_FINAL_ASSEMBLY: c_int = 0;
pub const INSERT_VALUES: c_int = 1;
pub const KSP_NORM_UNPRECONDITIONED: c_int = 2;
pub const PC_RIGHT: c_int = 1;
pub const SNES_CONVERGED_ITERATING: c_int = 0;
pub const SNES_CONVERGED_USER: c_int = 7;
pub const SNES_DIVERGED_USER: c_int = -12;
/// Any error code other than zero ends the present call.
pub const PETSC_ERR_USER: PetscErrorCode = 83;

pub type ErrorHandler = unsafe extern "C" fn(
    MPI_Comm,
    c_int,
    *const c_char,
    *const c_char,
    PetscErrorCode,
    c_int,
    *const c_char,
    *mut c_void,
) -> PetscErrorCode;
pub type SNESFunctionFn = unsafe extern "C" fn(SNES, Vec, Vec, *mut c_void) -> PetscErrorCode;
pub type SNESJacobianFn = unsafe extern "C" fn(SNES, Vec, Mat, Mat, *mut c_void) -> PetscErrorCode;
pub type SNESConvergenceFn =
    unsafe extern "C" fn(SNES, PetscInt, f64, f64, f64, *mut c_int, *mut c_void) -> PetscErrorCode;
/// The iterate, the direction, the new iterate, and whether the last two were changed.
pub type SNESPostCheckFn = unsafe extern "C" fn(
    SNESLineSearch,
    Vec,
    Vec,
    Vec,
    *mut PetscBool,
    *mut PetscBool,
    *mut c_void,
) -> PetscErrorCode;
pub type SNESMonitorFn = unsafe extern "C" fn(SNES, PetscInt, f64, *mut c_void) -> PetscErrorCode;
pub type KSPMonitorFn = unsafe extern "C" fn(KSP, PetscInt, f64, *mut c_void) -> PetscErrorCode;
pub type MatMFFDFn = unsafe extern "C" fn(*mut c_void, Vec, Vec) -> PetscErrorCode;
pub type DestroyFn = unsafe extern "C" fn(*mut *mut c_void) -> PetscErrorCode;

unsafe extern "C" {
    pub static PETSC_COMM_WORLD: MPI_Comm;

    pub fn PetscInitializeNoArguments() -> PetscErrorCode;
    pub fn PetscPushErrorHandler(h: Option<ErrorHandler>, ctx: *mut c_void) -> PetscErrorCode;
    pub fn PetscReturnErrorHandler(
        comm: MPI_Comm,
        line: c_int,
        function: *const c_char,
        file: *const c_char,
        n: PetscErrorCode,
        p: c_int,
        message: *const c_char,
        ctx: *mut c_void,
    ) -> PetscErrorCode;
    pub fn PetscErrorMessage(
        n: PetscErrorCode,
        text: *mut *const c_char,
        specific: *mut *const c_char,
    ) -> PetscErrorCode;
    pub fn PetscOptionsClear(options: PetscOptions) -> PetscErrorCode;
    pub fn PetscOptionsSetValue(
        options: PetscOptions,
        name: *const c_char,
        value: *const c_char,
    ) -> PetscErrorCode;

    pub fn VecCreateSeq(comm: MPI_Comm, n: PetscInt, v: *mut Vec) -> PetscErrorCode;
    pub fn VecSetFromOptions(v: Vec) -> PetscErrorCode;
    pub fn VecDestroy(v: *mut Vec) -> PetscErrorCode;
    pub fn VecGetArrayRead(v: Vec, a: *mut *const f64) -> PetscErrorCode;
    pub fn VecRestoreArrayRead(v: Vec, a: *mut *const f64) -> PetscErrorCode;
    pub fn VecGetArray(v: Vec, a: *mut *mut f64) -> PetscErrorCode;
    pub fn VecRestoreArray(v: Vec, a: *mut *mut f64) -> PetscErrorCode;

    pub fn MatCreateSeqAIJ(
        comm: MPI_Comm,
        rows: PetscInt,
        columns: PetscInt,
        most: PetscInt,
        in_row: *const PetscInt,
        m: *mut Mat,
    ) -> PetscErrorCode;
    pub fn MatSetOptionsPrefix(m: Mat, prefix: *const c_char) -> PetscErrorCode;
    pub fn MatSetFromOptions(m: Mat) -> PetscErrorCode;
    pub fn MatSetValues(
        m: Mat,
        n_rows: PetscInt,
        rows: *const PetscInt,
        n_columns: PetscInt,
        columns: *const PetscInt,
        values: *const f64,
        mode: c_int,
    ) -> PetscErrorCode;
    pub fn MatAssemblyBegin(m: Mat, kind: c_int) -> PetscErrorCode;
    pub fn MatAssemblyEnd(m: Mat, kind: c_int) -> PetscErrorCode;
    pub fn MatDestroy(m: *mut Mat) -> PetscErrorCode;
    pub fn MatMFFDSetFunction(m: Mat, f: Option<MatMFFDFn>, ctx: *mut c_void) -> PetscErrorCode;
    pub fn MatSNESMFSetReuseBase(m: Mat, reuse: PetscBool) -> PetscErrorCode;

    pub fn SNESCreate(comm: MPI_Comm, s: *mut SNES) -> PetscErrorCode;
    pub fn SNESDestroy(s: *mut SNES) -> PetscErrorCode;
    pub fn SNESSetFunction(
        s: SNES,
        r: Vec,
        f: Option<SNESFunctionFn>,
        ctx: *mut c_void,
    ) -> PetscErrorCode;
    pub fn SNESSetJacobian(
        s: SNES,
        a: Mat,
        p: Mat,
        f: Option<SNESJacobianFn>,
        ctx: *mut c_void,
    ) -> PetscErrorCode;
    pub fn SNESGetJacobian(
        s: SNES,
        a: *mut Mat,
        p: *mut Mat,
        f: *mut Option<SNESJacobianFn>,
        ctx: *mut c_void,
    ) -> PetscErrorCode;
    pub fn SNESGetKSP(s: SNES, k: *mut KSP) -> PetscErrorCode;
    pub fn SNESSetMaxLinearSolveFailures(s: SNES, n: PetscInt) -> PetscErrorCode;
    pub fn SNESSetConvergenceTest(
        s: SNES,
        f: Option<SNESConvergenceFn>,
        ctx: *mut c_void,
        destroy: Option<DestroyFn>,
    ) -> PetscErrorCode;
    pub fn SNESMonitorSet(
        s: SNES,
        f: Option<SNESMonitorFn>,
        ctx: *mut c_void,
        destroy: Option<DestroyFn>,
    ) -> PetscErrorCode;
    pub fn SNESSetTolerances(
        s: SNES,
        absolute: f64,
        relative: f64,
        step: f64,
        iterations: PetscInt,
        evaluations: PetscInt,
    ) -> PetscErrorCode;
    pub fn SNESSetDivergenceTolerance(s: SNES, tolerance: f64) -> PetscErrorCode;
    pub fn SNESSetFromOptions(s: SNES) -> PetscErrorCode;
    pub fn SNESSetSolution(s: SNES, x: Vec) -> PetscErrorCode;
    pub fn SNESGetLineSearch(s: SNES, l: *mut SNESLineSearch) -> PetscErrorCode;
    pub fn SNESLineSearchSetPostCheck(
        l: SNESLineSearch,
        f: Option<SNESPostCheckFn>,
        ctx: *mut c_void,
    ) -> PetscErrorCode;
    pub fn SNESSetUp(s: SNES) -> PetscErrorCode;
    pub fn SNESSolve(s: SNES, b: Vec, x: Vec) -> PetscErrorCode;
    pub fn SNESGetIterationNumber(s: SNES, n: *mut PetscInt) -> PetscErrorCode;
    pub fn SNESGetLinearSolveIterations(s: SNES, n: *mut PetscInt) -> PetscErrorCode;
    pub fn SNESGetNumberFunctionEvals(s: SNES, n: *mut PetscInt) -> PetscErrorCode;
    pub fn SNESGetConvergedReason(s: SNES, reason: *mut c_int) -> PetscErrorCode;

    pub fn KSPCreate(comm: MPI_Comm, k: *mut KSP) -> PetscErrorCode;
    pub fn KSPDestroy(k: *mut KSP) -> PetscErrorCode;
    pub fn KSPSetOperators(k: KSP, a: Mat, p: Mat) -> PetscErrorCode;
    pub fn KSPSetInitialGuessNonzero(k: KSP, yes: PetscBool) -> PetscErrorCode;
    pub fn KSPSetFromOptions(k: KSP) -> PetscErrorCode;
    pub fn KSPSolve(k: KSP, b: Vec, x: Vec) -> PetscErrorCode;
    pub fn KSPGetIterationNumber(k: KSP, n: *mut PetscInt) -> PetscErrorCode;
    pub fn KSPGetConvergedReason(k: KSP, reason: *mut c_int) -> PetscErrorCode;
    pub fn KSPGetPC(k: KSP, p: *mut PC) -> PetscErrorCode;
    pub fn PCSetType(p: PC, name: *const c_char) -> PetscErrorCode;
    pub fn KSPSetTolerances(
        k: KSP,
        relative: f64,
        absolute: f64,
        divergence: f64,
        iterations: PetscInt,
    ) -> PetscErrorCode;
    pub fn KSPSetPCSide(k: KSP, side: c_int) -> PetscErrorCode;
    pub fn KSPSetNormType(k: KSP, norm: c_int) -> PetscErrorCode;
    pub fn KSPMonitorSet(
        k: KSP,
        f: Option<KSPMonitorFn>,
        ctx: *mut c_void,
        destroy: Option<DestroyFn>,
    ) -> PetscErrorCode;

    /// Of the C library: PETSc prints through its buffers.
    pub fn fflush(stream: *mut c_void) -> c_int;
}
