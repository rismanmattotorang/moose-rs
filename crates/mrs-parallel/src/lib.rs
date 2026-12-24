// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Several processes that run one problem.
//!
//! Started by `mpiexec -n N moose-rs ...`, every process reads the input and holds the whole
//! mesh and solution (a replicated mesh, in the words of libMesh). The processes take the same
//! steps; of the element and face loops that build residuals and Jacobians each computes its
//! part and all exchange the contributions ([`mrs_assembly::Share`]). The contributions are
//! added in the order of a single process, so results have the same bits for any number of
//! processes. Only the first process writes files and speaks.
//!
//! What this does not do: the memory of a process does not shrink with their number, and the
//! linear solves, auxiliary objects and postprocessors are computed by every process.
//!
//! Without the feature `mpi` this crate has no dependency and [`start`] finds one process.
#![forbid(unsafe_code)]

mod files;

use mrs_core::Result;

/// The processes of this run. MPI ends when this value is dropped.
pub struct Processes {
    pub rank: usize,
    pub size: usize,
    /// The directory of processes that share through files.
    files: Option<std::path::PathBuf>,
    #[cfg(feature = "mpi")]
    _universe: Option<mpi::environment::Universe>,
}

impl Processes {
    /// Whether this process writes the output.
    pub fn speaks(&self) -> bool {
        self.rank == 0
    }

    /// Ends all processes after an error. A process that just left would keep the others
    /// waiting for its part.
    pub fn abort(&self) -> ! {
        if let Some(dir) = &self.files {
            files::Files::give_up(dir);
            std::process::exit(1)
        }
        #[cfg(feature = "mpi")]
        if self.size > 1 {
            use mpi::traits::Communicator;
            mpi::topology::SimpleCommunicator::world().abort(1);
        }
        std::process::exit(1)
    }
}

/// Whether this program was built with MPI.
pub const BUILT: bool = cfg!(feature = "mpi");

/// Joins the processes that `mpiexec` started and lets them share the assembly. Call it once,
/// before a problem is built.
pub fn start() -> Result<Processes> {
    if let Some(group) = files::Files::from_env()? {
        use mrs_assembly::Share;
        let (rank, size) = (group.rank(), group.size());
        let files = std::env::var_os("MRS_SHARE_DIR").map(Into::into);
        if size > 1 {
            mrs_assembly::share_among(std::sync::Arc::new(group));
        }
        return Ok(Processes {
            rank,
            size,
            files,
            #[cfg(feature = "mpi")]
            _universe: None,
        });
    }
    #[cfg(feature = "mpi")]
    return with_mpi::start();
    #[cfg(not(feature = "mpi"))]
    Ok(Processes {
        rank: 0,
        size: 1,
        files: None,
    })
}

#[cfg(feature = "mpi")]
mod with_mpi {
    use super::Processes;
    use mpi::Count;
    use mpi::datatype::PartitionMut;
    use mpi::environment::Threading;
    use mpi::topology::SimpleCommunicator;
    use mpi::traits::{Communicator, CommunicatorCollectives};
    use mrs_core::{Error, Result};
    use std::sync::Arc;

    /// The world of MPI. It holds no handle: the world communicator is a constant of MPI.
    struct World {
        rank: usize,
        size: usize,
    }

    impl mrs_assembly::Share for World {
        fn rank(&self) -> usize {
            self.rank
        }
        fn size(&self) -> usize {
            self.size
        }
        fn exchange(&self, mine: &[f64]) -> Result<Vec<f64>> {
            let large = || Error::solve("too many numbers for one exchange between processes");
            let world = SimpleCommunicator::world();
            let n = Count::try_from(mine.len()).map_err(|_| large())?;
            let mut counts: Vec<Count> = vec![0; self.size];
            world.all_gather_into(&n, &mut counts[..]);
            let mut starts = Vec::with_capacity(self.size);
            let mut total: Count = 0;
            for &c in &counts {
                starts.push(total);
                total = total.checked_add(c).ok_or_else(large)?;
            }
            let mut all = vec![0.0; usize::try_from(total).map_err(|_| large())?];
            {
                let mut parts = PartitionMut::new(&mut all[..], counts, &starts[..]);
                world.all_gather_varcount_into(mine, &mut parts);
            }
            Ok(all)
        }
    }

    pub fn start() -> Result<Processes> {
        // threads of this program compute; one thread at a time calls MPI, between the colours
        let (universe, level) = mpi::initialize_with_threading(Threading::Serialized)
            .ok_or_else(|| Error::input("MPI was started before"))?;
        if level < Threading::Serialized {
            return Err(Error::input(
                "this MPI library does not allow calls from several threads in turn",
            ));
        }
        let world = universe.world();
        let rank = usize::try_from(world.rank()).unwrap_or(0);
        let size = usize::try_from(world.size()).unwrap_or(1);
        if size > 1 {
            mrs_assembly::share_among(Arc::new(World { rank, size }));
        }
        Ok(Processes {
            rank,
            size,
            files: None,
            _universe: Some(universe),
        })
    }
}
