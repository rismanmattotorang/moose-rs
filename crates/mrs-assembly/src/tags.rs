// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Tags: which vectors and matrices a term contributes to besides the residual and the
//! Jacobian (`TaggingInterface.C`).

use super::Physics;

/// The vectors and matrices that a term fills, one bit each. Bit 0 stands for the residual and
/// for the Jacobian.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tags {
    pub vectors: u64,
    /// Vectors that get the absolute value of what the term gives to each element.
    pub abs: u64,
    pub matrices: u64,
}
impl Default for Tags {
    fn default() -> Self {
        Self {
            vectors: 1,
            abs: 0,
            matrices: 1,
        }
    }
}
impl Tags {
    /// The term is in only one of the residual and the Jacobian.
    fn uneven(&self) -> bool {
        (self.vectors ^ self.matrices) & 1 != 0
    }
}

/// The vector or matrix to assemble, by its bit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pick {
    /// The residual, and with it the Jacobian if every term is in both.
    System,
    Vector(u8),
    /// The part of a vector that consists of absolute values.
    Abs(u8),
    Matrix(u8),
    /// Whatever is given, whose tags were checked before.
    Alone,
}
impl Pick {
    #[inline]
    pub(crate) fn takes(self, t: &Tags) -> bool {
        match self {
            Self::System => t.vectors & 1 != 0,
            Self::Vector(k) => t.vectors >> k & 1 != 0,
            Self::Abs(k) => t.abs >> k & 1 != 0,
            Self::Matrix(k) => t.matrices >> k & 1 != 0,
            Self::Alone => true,
        }
    }
    pub(crate) fn is_abs(self) -> bool {
        matches!(self, Self::Abs(_))
    }
}

impl Physics {
    /// Some term is in only one of the residual and the Jacobian, so that they must be
    /// assembled separately.
    pub fn uneven(&self) -> bool {
        let terms = (self
            .kernels
            .iter()
            .chain(&self.side_bcs)
            .chain(&self.scalars))
        .chain(self.points.iter().map(|p| &p.term));
        terms.map(|t| &t.tags).any(Tags::uneven)
            || self.nodes.iter().any(|t| t.tags.uneven())
            || self.nodal_bcs.iter().any(|t| t.tags.uneven())
            || self.faces.iter().flat_map(|t| &t.tags).any(Tags::uneven)
    }
}
