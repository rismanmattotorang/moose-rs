// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Finds PETSc by `PETSC_DIR` (and `PETSC_ARCH`), else by `pkg-config`, and reads from its
//! headers which types it was built with.

use std::path::{Path, PathBuf};
use std::process::Command;

fn main() {
    println!("cargo::rustc-check-cfg=cfg(petsc_int64)");
    println!("cargo::rustc-check-cfg=cfg(petsc_mpi_int)");
    println!("cargo::rustc-check-cfg=cfg(petsc_enum_bool)");
    for v in ["PETSC_DIR", "PETSC_ARCH", "PKG_CONFIG_PATH"] {
        println!("cargo::rerun-if-env-changed={v}");
    }
    if std::env::var_os("CARGO_FEATURE_LINK").is_none() {
        return;
    }
    if let Err(e) = find() {
        println!("cargo::error={e}");
    }
}

fn find() -> Result<(), String> {
    let (lib, include) = match std::env::var("PETSC_DIR") {
        Ok(d) => {
            let root = PathBuf::from(d);
            let arch = std::env::var("PETSC_ARCH").unwrap_or_default();
            let built = root.join(arch);
            (
                built.join("lib"),
                vec![built.join("include"), root.join("include")],
            )
        }
        Err(_) => {
            let ask = |what: &str| -> Result<PathBuf, String> {
                let o = Command::new("pkg-config")
                    .args([&format!("--variable={what}"), "PETSc"])
                    .output();
                match o {
                    Ok(o) if o.status.success() => Ok(String::from_utf8_lossy(&o.stdout).trim().into()),
                    _ => Err("PETSc was not found: set PETSC_DIR (and PETSC_ARCH), or make 'pkg-config PETSc' work".into()),
                }
            };
            (ask("libdir")?, vec![ask("includedir")?])
        }
    };
    let header = |name: &str| -> Result<String, String> {
        (include.iter())
            .find_map(|d| std::fs::read_to_string(d.join(name)).ok())
            .ok_or_else(|| format!("'{name}' was not found in {include:?}"))
    };
    let conf = header("petscconf.h")?;
    let has = |name: &str| {
        conf.lines()
            .any(|l| l.split_whitespace().nth(1) == Some(name))
    };
    if has("PETSC_USE_COMPLEX") || !has("PETSC_USE_REAL_DOUBLE") {
        return Err("PETSc must be built with real numbers in double precision".into());
    }
    if has("PETSC_USE_64BIT_INDICES") {
        println!("cargo::rustc-cfg=petsc_int64");
    }
    // the type of a communicator is a pointer in Open MPI and an integer elsewhere
    if !has("PETSC_HAVE_OPENMPI") && !has("PETSC_HAVE_OMPI_MAJOR_VERSION") {
        println!("cargo::rustc-cfg=petsc_mpi_int");
    }
    if !header("petscsystypes.h")?.contains("typedef bool PetscBool;") {
        println!("cargo::rustc-cfg=petsc_enum_bool");
    }
    let version = header("petscversion.h")?;
    let number = |name: &str| -> Option<u32> {
        let l = (version.lines()).find(|l| l.split_whitespace().nth(1) == Some(name))?;
        l.split_whitespace().nth(2)?.parse().ok()
    };
    let (major, minor) = (number("PETSC_VERSION_MAJOR"), number("PETSC_VERSION_MINOR"));
    if major != Some(3) || minor.is_none_or(|m| m < 24) {
        return Err(format!(
            "PETSc 3.24 or later is needed; {major:?}.{minor:?} was found"
        ));
    }
    link(&lib);
    Ok(())
}

fn link(lib: &Path) {
    println!("cargo::rustc-link-search=native={}", lib.display());
    println!("cargo::rustc-link-lib=dylib=petsc");
}
