// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Search for the closest of many points (`KDTree`).
//!
//! Where several points are equally close, the one that is found depends on how the tree is
//! divided and walked. Both follow nanoflann, which MOOSE uses: the box is cut in the middle of
//! its longest side along which the points spread most, and the nearer half is visited first.

use crate::Point;

enum Node {
    /// Range of `order`.
    Leaf(usize, usize),
    Split {
        axis: usize,
        /// End of the points below the cut, and start of those above.
        low: f64,
        high: f64,
        below: usize,
        above: usize,
    },
}

pub struct Tree {
    points: Vec<Point>,
    order: Vec<usize>,
    nodes: Vec<Node>,
    bounds: [Point; 2],
}

/// The closest points so far, by squared distance.
struct Found {
    most: usize,
    all: Vec<(f64, usize)>,
}
impl Found {
    fn worst(&self) -> f64 {
        match self.all.len() < self.most {
            true => f64::MAX,
            false => self.all[self.most - 1].0,
        }
    }
    fn add(&mut self, r: f64, i: usize) {
        let at = self.all.partition_point(|a| a.0 <= r);
        self.all.insert(at, (r, i));
        self.all.truncate(self.most);
    }
}

impl Tree {
    pub fn new(points: Vec<Point>, leaf: usize) -> Self {
        let mut t = Self {
            order: (0..points.len()).collect(),
            points,
            nodes: Vec::new(),
            bounds: [[0.0; 3]; 2],
        };
        if !t.points.is_empty() {
            let mut b = t.around(0, t.points.len());
            t.divide(0, t.points.len(), &mut b, leaf.max(1));
            t.bounds = b;
        }
        t
    }
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
    pub fn len(&self) -> usize {
        self.points.len()
    }
    pub fn point(&self, i: usize) -> Point {
        self.points[i]
    }

    fn around(&self, from: usize, to: usize) -> [Point; 2] {
        let mut b = [self.points[self.order[from]]; 2];
        for &i in &self.order[from..to] {
            for k in 0..3 {
                b[0][k] = b[0][k].min(self.points[i][k]);
                b[1][k] = b[1][k].max(self.points[i][k]);
            }
        }
        b
    }

    /// `divideTree`; `b` becomes the box of the points. Returns the number of the node.
    fn divide(&mut self, from: usize, to: usize, b: &mut [Point; 2], leaf: usize) -> usize {
        let me = self.nodes.len();
        self.nodes.push(Node::Leaf(from, to));
        if to - from <= leaf {
            *b = self.around(from, to);
            return me;
        }
        let (at, axis, cut) = self.split(from, to, b);
        let (mut lower, mut upper) = (*b, *b);
        lower[1][axis] = cut;
        upper[0][axis] = cut;
        let below = self.divide(from, from + at, &mut lower, leaf);
        let above = self.divide(from + at, to, &mut upper, leaf);
        self.nodes[me] = Node::Split {
            axis,
            low: lower[1][axis],
            high: upper[0][axis],
            below,
            above,
        };
        for k in 0..3 {
            b[0][k] = lower[0][k].min(upper[0][k]);
            b[1][k] = lower[1][k].max(upper[1][k]);
        }
        me
    }

    /// `middleSplit_`
    fn split(&mut self, from: usize, to: usize, b: &[Point; 2]) -> (usize, usize, f64) {
        let span = |k: usize| b[1][k] - b[0][k];
        let most = span(0).max(span(1)).max(span(2));
        let tight = self.around(from, to);
        let (mut axis, mut spread) = (0, -1.0);
        for k in 0..3 {
            let s = tight[1][k] - tight[0][k];
            if span(k) > (1.0 - 1e-5) * most && s > spread {
                (axis, spread) = (k, s);
            }
        }
        let middle = (b[0][axis] + b[1][axis]) / 2.0;
        let cut = if middle < tight[0][axis] {
            tight[0][axis]
        } else if middle > tight[1][axis] {
            tight[1][axis]
        } else {
            middle
        };
        let n = to - from;
        // first those below the cut, then those on it
        let first = self.sweep(from, 0, n, |x| x < cut, axis);
        let second = self.sweep(from, first, n, |x| x <= cut, axis);
        let half = n / 2;
        let at = if first > half {
            first
        } else if second < half {
            second
        } else {
            half
        };
        (at, axis, cut)
    }

    /// One pass of `planeSplit`: brings those that fulfil `to_front` to the start.
    fn sweep(
        &mut self,
        from: usize,
        start: usize,
        n: usize,
        to_front: impl Fn(f64) -> bool,
        axis: usize,
    ) -> usize {
        let (mut left, mut right) = (start, n - 1);
        loop {
            let front = |t: &Self, i: usize| to_front(t.points[t.order[from + i]][axis]);
            while left <= right && front(self, left) {
                left += 1;
            }
            while right > 0 && left <= right && !front(self, right) {
                right -= 1;
            }
            if left > right || right == 0 {
                return left;
            }
            self.order.swap(from + left, from + right);
            left += 1;
            right -= 1;
        }
    }

    /// The `n` closest points, nearest first, with the squares of their distances.
    pub fn nearest(&self, x: Point, n: usize) -> Vec<(f64, usize)> {
        let mut found = Found {
            most: n.max(1),
            all: Vec::new(),
        };
        if !self.points.is_empty() {
            let mut away: Point = std::array::from_fn(|k| {
                let out = (self.bounds[0][k] - x[k])
                    .max(x[k] - self.bounds[1][k])
                    .max(0.0);
                out * out
            });
            let r = away.iter().sum();
            self.walk(0, &x, r, &mut away, &mut found);
        }
        found.all
    }

    /// `searchLevel`
    fn walk(&self, node: usize, x: &Point, r: f64, away: &mut Point, found: &mut Found) {
        match self.nodes[node] {
            Node::Leaf(from, to) => {
                let worst = found.worst();
                for &i in &self.order[from..to] {
                    let p = &self.points[i];
                    let d = (0..3).map(|k| (x[k] - p[k]) * (x[k] - p[k])).sum();
                    if d < worst {
                        found.add(d, i);
                    }
                }
            }
            Node::Split {
                axis,
                low,
                high,
                below,
                above,
            } => {
                let at = x[axis];
                let (first, second, cut) = match (at - low) + (at - high) < 0.0 {
                    true => (below, above, (at - high) * (at - high)),
                    false => (above, below, (at - low) * (at - low)),
                };
                self.walk(first, x, r, away, found);
                let old = away[axis];
                let r = r + cut - old;
                away[axis] = cut;
                if r <= found.worst() {
                    self.walk(second, x, r, away, found);
                }
                away[axis] = old;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_what_a_full_search_finds() {
        let f = |i: usize, a: usize, m: usize| ((i * a) % m) as f64 / m as f64;
        let points: Vec<Point> = (0..200)
            .map(|i| [f(i, 37, 101), f(i, 53, 97), f(i, 11, 13)])
            .collect();
        for leaf in [1, 10] {
            let t = Tree::new(points.clone(), leaf);
            for j in 0..60 {
                let x = [f(j, 7, 61) * 1.2, f(j, 5, 59), f(j, 3, 53) - 0.1];
                let mut all: Vec<f64> = (points.iter())
                    .map(|p| (0..3).map(|k| (x[k] - p[k]).powi(2)).sum())
                    .collect();
                all.sort_by(f64::total_cmp);
                for n in [1, 3, 8] {
                    let got: Vec<f64> = t.nearest(x, n).iter().map(|a| a.0).collect();
                    assert_eq!(got, all[..n]);
                }
            }
        }
        assert!(Tree::new(Vec::new(), 10).nearest([0.0; 3], 1).is_empty());
        let same = Tree::new(vec![[1.0; 3]; 30], 4);
        assert_eq!(same.nearest([0.0; 3], 40).len(), 30);
    }
}
