//! Any text gives a tree or an error, and an accepted tree survives rendering.
#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|text: &str| {
    if let Ok(mut n) = mrs_hit::parse("fuzz", text) {
        let shown = mrs_hit::format(&n);
        let again = mrs_hit::parse("fuzz", &shown).expect("rendered text parses");
        assert_eq!(shown, mrs_hit::format(&again));
        let _ = mrs_hit::expand(&mut n);
    }
});
