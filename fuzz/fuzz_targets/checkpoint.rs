//! Corrupt checkpoints give errors.
#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|bytes: &[u8]| {
    // the checksum would stop nearly every input, so it is made to fit
    if let Ok(s) = mrs_io::Store::from_bytes(&mrs_io::sealed(bytes))
        && let Ok(m) = mrs_io::mesh_of(&s)
    {
        let _ = mrs_io::store_mesh(&m).to_bytes();
    }
    let _ = mrs_io::Store::from_archive(bytes);
});
