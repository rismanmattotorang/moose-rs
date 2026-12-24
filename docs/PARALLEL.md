# Several processes (MPI)

moose-rs can be built against an installed MPI library and then runs under `mpiexec`:

```bash
cargo build --release -p mrs-cli --features mpi      # needs `mpicc` on the PATH
mpiexec -n 4 target/release/moose-rs -i examples/heat_block.i
```

Without the feature `mpi` the program has no dependency on MPI and runs as one process.

## What the processes share

Every process reads the input and holds the whole mesh and the whole solution; libMesh calls this
a replicated mesh. All processes take the same steps. Of the loops over elements and faces that
build residuals and Jacobians, each process computes its part, and all processes exchange the
element vectors and matrices before any of them is added (`mrs_assembly::Share`, crate
`mrs-parallel`). Only the first process writes files and prints.

## Results do not depend on the number of processes

The elements of one colour have no unknown in common. For each colour, the contributions of all
processes are added by every process in the order of the colour, which is the order one process
alone uses. Each entry of the residual and of the matrix therefore receives the same summands in
the same order, and the result has the same bits for one, two or more processes. This extends the
rule for threads (invariant 4 of `CLAUDE.md`) to processes. If a process cannot compute its part,
nothing of that colour is added and every process computes the whole colour, so the error is the
one a single process reports.

## Evidence

Measured on 2026-12-23 (iMac, Core i3-8100, macOS 15): `examples/heat_block.i` and the upstream
inputs `kernels/ad_simple_diffusion/ad_simple_diffusion.i` and `time_integrators/bdf2/bdf2.i`,
each with `Mesh/nx=30 Mesh/ny=30`, run by one, two and three processes. The Exodus and CSV files
and the console of the first process are identical byte for byte (`cmp`) in all three runs.

These runs coupled the processes through files instead of MPI: with the variables
`MRS_SHARE_DIR`, `MRS_SHARE_RANK` and `MRS_SHARE_SIZE` set, processes started by hand exchange
their contributions through the files of a directory. That way is slow and meant for tests. It
uses the same sharing code as MPI; only the exchange itself differs.

**The exchange through MPI is compiled but not yet run with more than one process.** On the test
machine Open MPI 5.0.7 could not start two processes (`MPI_Init` fails with "PML add procs
failed" for a C program of ten lines as well), so this has to be repeated on a machine with a
working MPI before it is relied on.

## Limits

* Memory is not distributed: every process holds the whole problem. This is not the way to a
  problem that does not fit into one machine.
* The linear solves, auxiliary objects, postprocessors, mortar segments and transfers are computed
  by every process. Only the assembly loops are shared, so the gain is bounded by their share of
  the run time.
* Processes other than the first print nothing, but a warning that is printed outside of a
  problem's console may appear once for each process.
* The feature `mpi` is separate from the feature `petsc`; `--petsc` together with several
  processes has not been tried.
* The upstream tests marked `min_parallel` are still skipped by the test runner.
