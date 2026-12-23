// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Simplified forms: a few chosen parameters of an input with plain names, units and limits,
//! for people who use a model without knowing its inside.

use crate::document::Document;
use serde::{Deserialize, Serialize};

/// One quantity that a user of the form may set.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Entry {
    /// Parameter in the input.
    pub path: String,
    pub label: String,
    pub unit: String,
    pub help: String,
    pub min: Option<f64>,
    pub max: Option<f64>,
    /// Values to choose from, instead of free text.
    pub choices: Vec<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Form {
    pub title: String,
    pub description: String,
    pub entries: Vec<Entry>,
    /// Postprocessors shown as results.
    pub results: Vec<String>,
}

/// Name of the file with the form of an input.
pub fn file_of(input: &str) -> String {
    format!("{}.form.json", input.strip_suffix(".i").unwrap_or(input))
}

impl Entry {
    /// What is wrong with a value.
    pub fn check(&self, value: &str) -> Option<String> {
        if !self.choices.is_empty() {
            let known = self.choices.iter().any(|c| c == value);
            return (!known).then(|| format!("choose one of: {}", self.choices.join(", ")));
        }
        if self.min.is_none() && self.max.is_none() {
            return None;
        }
        let Ok(v) = value.trim().parse::<f64>() else {
            return Some(format!("'{value}' is not a number"));
        };
        let unit = if self.unit.is_empty() {
            String::new()
        } else {
            format!(" {}", self.unit)
        };
        match (self.min, self.max) {
            _ if v.is_nan() => Some("this is not a number".into()),
            (Some(a), _) if v < a => Some(format!("at least {a}{unit}")),
            (_, Some(b)) if v > b => Some(format!("at most {b}{unit}")),
            _ => None,
        }
    }
}

impl Form {
    pub fn parse(text: &str) -> Result<Self, String> {
        serde_json::from_str(text).map_err(|e| format!("the form cannot be read: {e}"))
    }
    pub fn to_text(&self) -> String {
        serde_json::to_string_pretty(self).unwrap_or_default() + "\n"
    }
    /// Entries whose parameter is not in the input.
    pub fn missing(&self, doc: &Document) -> Vec<&str> {
        let paths = self.entries.iter().map(|e| e.path.as_str());
        paths.filter(|p| doc.outline().field(p).is_none()).collect()
    }
    /// Adds a parameter, or removes it if it is there.
    pub fn toggle(&mut self, path: &str) {
        let n = self.entries.len();
        self.entries.retain(|e| e.path != path);
        if self.entries.len() == n {
            let words: Vec<&str> = path.rsplit('/').take(2).collect();
            let label: Vec<&str> = words.into_iter().rev().collect();
            self.entries.push(Entry {
                path: path.to_string(),
                label: label.join(" ").replace('_', " "),
                ..Entry::default()
            });
        }
    }
    /// Puts a value into the input if its limits allow it.
    pub fn apply(&self, doc: &mut Document, path: &str, value: &str) -> Result<(), String> {
        let e = self.entries.iter().find(|e| e.path == path);
        let e = e.ok_or_else(|| format!("'{path}' is not in the form"))?;
        match e.check(value) {
            Some(m) => Err(format!("{}: {m}", e.label)),
            None => doc.set(path, Some(value)),
        }
    }
}
