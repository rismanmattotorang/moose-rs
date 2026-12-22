//! Expressions of the user never crash the evaluator.
#![no_main]
use libfuzzer_sys::fuzz_target;

fuzz_target!(|text: &str| {
    if let Ok(e) = mrs_expr::Expr::parse(text, &["x", "y", "z", "t"]) {
        let _: f64 = e.eval(&[0.3, -1.5, 2.0, 1e3]);
    }
});
