//! Corrupt files must give errors, never panics or huge allocations.

use mrs_io::{Exodus, netcdf::File};
use mrs_mesh::{Box3, ElemType, generate};
use proptest::prelude::*;

fn sample() -> Vec<u8> {
    let b = Box3 {
        dim: 2,
        n: [2; 3],
        min: [0.0; 3],
        max: [1.0; 3],
        bias: [1.0; 3],
    };
    let (mut x, _) = Exodus::from_mesh(&generate(&b, ElemType::Quad4).unwrap());
    x.results.nodal_names = vec!["u".into()];
    let path =
        std::env::temp_dir().join(format!("mrs-hostile-{:?}.e", std::thread::current().id()));
    let mut w = mrs_io::Writer::create(&path, &x, &[]).unwrap();
    w.append(0.0, [&[0.0; 9][..]].into_iter(), std::iter::empty(), &[])
        .unwrap();
    let bytes = std::fs::read(&path).unwrap();
    std::fs::remove_file(&path).unwrap();
    bytes
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(400))]
    #[test]
    fn mutated_files(edits in prop::collection::vec((any::<prop::sample::Index>(), any::<u8>()), 1..12), cut in any::<prop::sample::Index>(), truncate in any::<bool>()) {
        let mut b = sample();
        for (i, v) in edits {
            let i = i.index(b.len());
            b[i] = v;
        }
        if truncate {
            b.truncate(cut.index(b.len()));
        }
        if let Ok(f) = File::parse(&b)
            && let Ok(x) = Exodus::from_file(&f)
        {
            let _ = x.to_mesh();
        }
    }
}
