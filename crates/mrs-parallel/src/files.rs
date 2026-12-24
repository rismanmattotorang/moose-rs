// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Processes that share through the files of one directory.
//!
//! This is for tests of the sharing where no MPI library runs: it is slow, and the processes
//! are started by hand. Each process is told the directory, its number and how many there are
//! by the variables `MRS_SHARE_DIR`, `MRS_SHARE_RANK` and `MRS_SHARE_SIZE`.

use mrs_core::{Error, Result};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

/// How long a process waits for the others.
const PATIENCE: Duration = Duration::from_secs(600);

pub(crate) struct Files {
    dir: PathBuf,
    rank: usize,
    size: usize,
    /// Number of the next exchange; all processes count alike, since they take the same steps.
    round: AtomicUsize,
}

impl Files {
    /// The group that the environment describes, if it describes one.
    pub(crate) fn from_env() -> Result<Option<Self>> {
        let Some(dir) = std::env::var_os("MRS_SHARE_DIR") else {
            return Ok(None);
        };
        let number = |name: &str| {
            let bad = || Error::input(format!("{name} must be a number"));
            std::env::var(name)
                .map_err(|_| bad())?
                .parse::<usize>()
                .map_err(|_| bad())
        };
        let (rank, size) = (number("MRS_SHARE_RANK")?, number("MRS_SHARE_SIZE")?);
        if rank >= size {
            return Err(Error::input("MRS_SHARE_RANK must be below MRS_SHARE_SIZE"));
        }
        Ok(Some(Self {
            dir: dir.into(),
            rank,
            size,
            round: AtomicUsize::new(0),
        }))
    }

    fn file(&self, round: usize, rank: usize) -> PathBuf {
        self.dir.join(format!("{round}.{rank}"))
    }

    /// Tells the others that this process gives up.
    pub(crate) fn give_up(dir: &std::path::Path) {
        let _ = std::fs::write(dir.join("abort"), b"");
    }
}

impl mrs_assembly::Share for Files {
    fn rank(&self) -> usize {
        self.rank
    }
    fn size(&self) -> usize {
        self.size
    }
    fn exchange(&self, mine: &[f64]) -> Result<Vec<f64>> {
        let io = |e: std::io::Error| Error::solve(format!("exchange between processes: {e}"));
        let round = self.round.fetch_add(1, Ordering::Relaxed);
        let bytes: Vec<u8> = mine.iter().flat_map(|x| x.to_le_bytes()).collect();
        // written under another name first, so that nobody reads a part of it
        let (part, whole) = (
            self.dir.join(format!("{round}.{}.part", self.rank)),
            self.file(round, self.rank),
        );
        std::fs::write(&part, bytes).map_err(io)?;
        std::fs::rename(&part, &whole).map_err(io)?;
        let start = Instant::now();
        let mut all = Vec::new();
        for rank in 0..self.size {
            let file = self.file(round, rank);
            let bytes = loop {
                match std::fs::read(&file) {
                    Ok(b) => break b,
                    Err(e) if e.kind() != std::io::ErrorKind::NotFound => return Err(io(e)),
                    Err(_) => {}
                }
                if self.dir.join("abort").exists() {
                    return Err(Error::solve("another process gave up"));
                }
                if start.elapsed() > PATIENCE {
                    return Err(Error::solve(format!("process {rank} did not answer")));
                }
                std::thread::sleep(Duration::from_micros(200));
            };
            let numbers = bytes.chunks_exact(8).map(|c| {
                let mut b = [0; 8];
                b.copy_from_slice(c);
                f64::from_le_bytes(b)
            });
            all.extend(numbers);
        }
        // the round before is read by all: every process is past it
        if round > 0 {
            let _ = std::fs::remove_file(self.file(round - 1, self.rank));
        }
        Ok(all)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_assembly::Share;

    #[test]
    fn three_processes_see_the_same_numbers() {
        let dir = std::env::temp_dir().join(format!("mrs-parallel-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("a directory");
        let run = |rank: usize| {
            let f = Files {
                dir: dir.clone(),
                rank,
                size: 3,
                round: AtomicUsize::new(0),
            };
            std::thread::spawn(move || {
                let mut seen = Vec::new();
                for round in 0..20 {
                    let mine = vec![(rank * 100 + round) as f64; rank + round % 2];
                    seen.push(f.exchange(&mine).expect("exchanged"));
                }
                seen
            })
        };
        let threads: Vec<_> = (0..3).map(run).collect();
        let seen: Vec<_> = threads
            .into_iter()
            .map(|t| t.join().expect("ends"))
            .collect();
        assert_eq!(seen[0], seen[1]);
        assert_eq!(seen[0], seen[2]);
        assert_eq!(seen[0][1], vec![1.0, 101.0, 101.0, 201.0, 201.0, 201.0]);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
