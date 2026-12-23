// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! What the front end asks of the service behind it. The desktop program calls the service
//! directly; the browser sends the same requests as JSON.

use crate::field::{Contents, On};
use crate::progress::Progress;
use crate::study::Study;
use serde::{Deserialize, Serialize};

pub type RunId = u64;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct RunOptions {
    /// 0 for the choice of the solver.
    pub threads: usize,
    /// Further arguments, such as `Block/param=value`.
    pub arguments: Vec<String>,
    /// Postprocessors go to a CSV file, also when the input does not ask for it.
    pub csv: bool,
    /// Continue from the newest checkpoint.
    pub recover: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Ask {
    /// What this service is and has.
    Hello,
    /// Description of the classes of the solver, as its `--json` prints it.
    Schema,
    List {
        folder: String,
    },
    Read {
        file: String,
    },
    Write {
        file: String,
        text: String,
    },
    /// Builds the problem without solving it.
    Check {
        file: String,
        text: String,
    },
    /// Makes the mesh of an input; the answer names a file with it.
    Mesh {
        file: String,
        text: String,
    },
    Run {
        file: String,
        options: RunOptions,
    },
    Stop {
        run: RunId,
    },
    Runs,
    /// Lines of the output from a number on, and the state.
    Follow {
        run: RunId,
        from: usize,
    },
    /// What a result file holds.
    Contents {
        file: String,
    },
    History {
        file: String,
        variable: String,
        on: On,
        index: usize,
    },
    /// Largest differences between two result files.
    Difference {
        file: String,
        other: String,
    },
    Table {
        file: String,
    },
    StartStudy {
        file: String,
        study: Study,
        options: RunOptions,
    },
    Studies,
    Versions {
        file: String,
    },
    SaveVersion {
        file: String,
        text: String,
        note: String,
    },
    ReadVersion {
        file: String,
        number: usize,
    },
}

impl Ask {
    /// Whether this changes files or starts something; such requests are logged.
    pub fn changes(&self) -> bool {
        matches!(
            self,
            Self::Write { .. }
                | Self::Check { .. }
                | Self::Mesh { .. }
                | Self::Run { .. }
                | Self::Stop { .. }
                | Self::StartStudy { .. }
                | Self::SaveVersion { .. }
        )
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Answer {
    Hello(Hello),
    Text(String),
    Folder(Vec<Entry>),
    Done,
    Checked(Checked),
    File(String),
    Started(RunId),
    Runs(Vec<Run>),
    Followed(Followed),
    Contents(Contents),
    History(Vec<[f64; 2]>),
    Difference(Vec<(String, f64)>),
    Table(crate::chart::Table),
    Studies(Vec<StudyState>),
    Versions(Vec<Version>),
    Version(Version),
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Hello {
    pub folder: String,
    pub solver: String,
    /// Why no solver can be started.
    pub problem: Option<String>,
    pub version: String,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Entry {
    pub name: String,
    pub is_folder: bool,
    pub size: u64,
}

/// What the solver says about an input.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Checked {
    pub ok: bool,
    pub output: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum State {
    Waiting,
    Running,
    Finished,
    Failed,
    Stopped,
}
impl State {
    pub fn is_over(self) -> bool {
        !matches!(self, Self::Waiting | Self::Running)
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Waiting => "waiting",
            Self::Running => "running",
            Self::Finished => "finished",
            Self::Failed => "failed",
            Self::Stopped => "stopped",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Run {
    pub id: RunId,
    pub file: String,
    /// Folder of the results, below that of the service.
    pub folder: String,
    pub command: String,
    pub state: State,
    pub exit_code: Option<i32>,
    pub seconds: f64,
    pub progress: Progress,
    /// Result files: Exodus and CSV.
    pub files: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Followed {
    pub run: Run,
    /// Number of the first of `lines`; larger than asked for if older ones are gone.
    pub first: usize,
    pub lines: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StudyState {
    pub id: u64,
    pub file: String,
    pub study: Study,
    pub cases: Vec<Case>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Case {
    pub values: Vec<String>,
    pub run: RunId,
    pub state: State,
    /// Last values of the postprocessors.
    pub results: Vec<(String, f64)>,
}
impl StudyState {
    /// Parameters and results in one table; text values are numbered.
    pub fn table(&self) -> crate::chart::Table {
        let mut names: Vec<String> = self.study.sweeps.iter().map(|s| s.path.clone()).collect();
        let done = || self.cases.iter().filter(|c| !c.results.is_empty());
        let mut columns: Vec<Vec<f64>> = (0..names.len())
            .map(|k| {
                done()
                    .enumerate()
                    .map(|(i, c)| c.values[k].parse().unwrap_or(i as f64))
                    .collect()
            })
            .collect();
        let results: Vec<String> = done().next().map_or(Vec::new(), |c| {
            c.results.iter().map(|r| r.0.clone()).collect()
        });
        for r in results {
            let value = |c: &Case| c.results.iter().find(|x| x.0 == r).map(|x| x.1);
            columns.push(done().map(|c| value(c).unwrap_or(f64::NAN)).collect());
            names.push(r);
        }
        crate::chart::Table { names, columns }
    }
}

/// A saved state of an input.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Version {
    pub number: usize,
    /// Seconds since 1970.
    pub saved: u64,
    pub note: String,
    /// Left out in lists.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub text: String,
}
