//! Corrupt surface files give errors, and accepted ones a consistent mesh.
#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|bytes: &[u8]| {
    if let Ok(m) = mrs_io::stl::read(bytes) {
        assert!(m.conn.iter().all(|&n| (n as usize) < m.n_nodes()));
        assert_eq!(m.conn.len(), 3 * m.n_elems());
    }
});
