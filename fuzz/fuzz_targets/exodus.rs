//! Corrupt mesh files give errors.
#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|bytes: &[u8]| {
    if let Ok(f) = mrs_io::netcdf::File::parse(bytes)
        && let Ok(x) = mrs_io::Exodus::from_file(&f)
    {
        let _ = x.to_mesh();
    }
});
