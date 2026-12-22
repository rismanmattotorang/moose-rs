//! Expressions come from input files: none may crash or hang the interpreter.

use mrs_expr::Expr;
use proptest::prelude::*;

proptest! {
    #[test]
    fn arbitrary_text(s in "[xyzt0-9.e+*/^()<>=!&|,:;a-c -]{0,60}") {
        if let Ok(e) = Expr::parse(&s, &["x", "y", "z", "t"]) {
            let _: f64 = e.eval(&[0.3, -1.5, 2.0, 1e3]);
        }
    }

    #[test]
    fn arithmetic_agrees_with_rust(a in -9i32..9, b in 1i32..9, x in -3.0f64..3.0) {
        let e = Expr::parse(&format!("({a}+x)*{b}-x/{b}"), &["x"]).unwrap();
        let (a, b) = (f64::from(a), f64::from(b));
        prop_assert!((e.eval(&[x]) - ((a + x) * b - x / b)).abs() < 1e-12);
    }
}

#[test]
fn deep_nesting_is_an_error() {
    for s in [
        "(".repeat(100_000),
        "-".repeat(100_000),
        "sin(".repeat(100_000),
    ] {
        assert!(Expr::parse(&s, &["x"]).is_err());
    }
}
