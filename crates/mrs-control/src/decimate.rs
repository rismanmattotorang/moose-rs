// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Reduction of a series to the width of a display (`SPECS.md` §19.2, Prop. 11 of the report).

/// Reduces a series, ordered by its first coordinate, to at most `4 * columns` points: of the
/// points that fall into one of `columns` equal intervals of the first coordinate, the first,
/// the lowest, the highest and the last are kept, in their order. Every interval keeps its
/// vertical extent, so a spike is never hidden. Points whose value is not a number are dropped.
pub fn decimate(points: &[(f64, f64)], columns: usize) -> Vec<(f64, f64)> {
    let sound: Vec<(f64, f64)> = (points.iter().copied())
        .filter(|p| p.0.is_finite() && !p.1.is_nan())
        .collect();
    let (Some(first), Some(last)) = (sound.first(), sound.last()) else {
        return Vec::new();
    };
    let (from, width) = (first.0, last.0 - first.0);
    if columns == 0 || sound.len() <= 4 * columns || !(width > 0.0) {
        return sound;
    }
    let column = |x: f64| (((x - from) / width * columns as f64) as usize).min(columns - 1);
    let mut out = Vec::with_capacity(4 * columns);
    let mut start = 0;
    while start < sound.len() {
        let c = column(sound[start].0);
        let mut end = start + 1;
        while end < sound.len() && column(sound[end].0) == c {
            end += 1;
        }
        let part = &sound[start..end];
        let (mut low, mut high) = (0, 0);
        for (i, p) in part.iter().enumerate() {
            if p.1 < part[low].1 {
                low = i;
            }
            if p.1 > part[high].1 {
                high = i;
            }
        }
        let mut keep = [0, low, high, part.len() - 1];
        keep.sort_unstable();
        for (k, &i) in keep.iter().enumerate() {
            if k == 0 || keep[k - 1] != i {
                out.push(part[i]);
            }
        }
        start = end;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    #[test]
    fn a_spike_is_kept() {
        let mut series: Vec<(f64, f64)> = (0..10_000).map(|i| (f64::from(i), 1.0)).collect();
        series[4321].1 = 1e6;
        let small = decimate(&series, 80);
        assert!(small.len() <= 320);
        assert!(small.contains(&(4321.0, 1e6)));
    }

    #[test]
    fn short_series_are_left_alone() {
        let series = [(0.0, 1.0), (1.0, f64::NAN), (2.0, 3.0)];
        assert_eq!(decimate(&series, 10), vec![(0.0, 1.0), (2.0, 3.0)]);
        assert!(decimate(&[], 10).is_empty());
    }

    proptest! {
        /// At most four points for each column, in the order of the series, with the same
        /// extent in every column and the same ends.
        #[test]
        fn extent_of_every_column_is_kept(
            values in proptest::collection::vec(-1e6f64..1e6, 1..600),
            columns in 1usize..40,
        ) {
            let series: Vec<(f64, f64)> =
                values.iter().enumerate().map(|(i, &v)| (i as f64, v)).collect();
            let small = decimate(&series, columns);
            prop_assert!(small.len() <= (4 * columns).max(series.len().min(4 * columns)));
            prop_assert!(small.windows(2).all(|w| w[0].0 <= w[1].0));
            prop_assert_eq!(small.first(), series.first());
            prop_assert_eq!(small.last(), series.last());
            let width = series.len() as f64 - 1.0;
            if width > 0.0 {
                let column = |x: f64| ((x / width * columns as f64) as usize).min(columns - 1);
                let extent = |s: &[(f64, f64)], c: usize| {
                    s.iter().filter(|p| column(p.0) == c).fold(
                        (f64::INFINITY, f64::NEG_INFINITY),
                        |(lo, hi), p| (lo.min(p.1), hi.max(p.1)),
                    )
                };
                for c in 0..columns {
                    prop_assert_eq!(extent(&small, c), extent(&series, c));
                }
            }
        }
    }
}
