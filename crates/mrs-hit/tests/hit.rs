use mrs_hit::{expand, format, merge, parse, parse_with_overrides};
use proptest::prelude::*;

const INPUT: &str = r#"
nx = 4 # cells
[Mesh]
  type = GeneratedMesh
  nx = ${nx}
  ny = '${fparse 2 * nx + 1}'
[]

[Kernels]
  # diffusion
  [./diff]
    type = Diffusion
    variable = 'u v'
    long = "a b"
           "c"
  [../]
[] # end
Outputs/exodus = true
"#;

#[test]
fn tree_and_values() {
    let mut n = parse("t.i", INPUT).unwrap();
    assert_eq!(n.str("Kernels/diff/variable").as_deref(), Some("u v"));
    assert_eq!(n.str("Kernels/diff/long").as_deref(), Some("a bc"));
    assert_eq!(n.str("Outputs/exodus").as_deref(), Some("true"));
    assert_eq!(n.find("Kernels/diff").unwrap().loc.to_string(), "t.i:11.3");
    let used = expand(&mut n).unwrap().used;
    assert_eq!(n.str("Mesh/nx").as_deref(), Some("4"));
    assert_eq!(n.str("Mesh/ny").as_deref(), Some("9"));
    assert!(used.contains("nx"));
}

#[test]
fn canonical_form() {
    let text = format(&parse("t.i", INPUT).unwrap());
    let expect = "nx = 4 # cells\n[Mesh]\n  type = GeneratedMesh\n  nx = ${nx}\n  ny = '${fparse 2 * nx \
                  + 1}'\n[]\n\n[Kernels]\n  # diffusion\n  [diff]\n    type = Diffusion\n    variable \
                  = 'u v'\n    long = \"a bc\"\n  []\n[] # end\n[Outputs]\n  exodus = true\n[]";
    assert_eq!(text, expect);
}

#[test]
fn overrides_and_merge() {
    let mut n = parse("t.i", "[A]\n  x = 1\n  x := 2\n[]").unwrap();
    assert_eq!(n.str("A/x").as_deref(), Some("2"));
    parse_with_overrides(&mut n, &["A/x=5".into(), "B/c/d=a b".into()]).unwrap();
    assert_eq!(n.str("A/x").as_deref(), Some("5"));
    assert_eq!(n.str("B/c/d").as_deref(), Some("a b"));
    merge(&parse("u.i", "[A]\n y=3\n[]").unwrap(), &mut n);
    assert_eq!(n.str("A/y").as_deref(), Some("3"));
}

#[test]
fn errors_carry_locations() {
    let msg = |s: &str| parse("e.i", s).unwrap_err().to_string();
    assert_eq!(
        msg("[A]\n x = 1\n"),
        "e.i:1.1: syntax error, unexpected end of file, expecting block terminator"
    );
    assert!(msg("[A]\n x = \n[]").starts_with("e.i:2.6: syntax error, unexpected end of line"));
    assert!(msg("x = 'abc").contains("unterminated"));
    let mut dup = parse("e.i", "[A]\n x=1\n x=2\n[]").unwrap();
    let e = parse_with_overrides(&mut dup, &[]).unwrap_err().to_string();
    assert_eq!(
        e,
        "e.i:2.2: parameter 'A/x' supplied multiple times\ne.i:3.2: parameter 'A/x' supplied \
         multiple times"
    );
    for bad in [
        "x = ${y}",
        "x = ${range 1 5 0}",
        "x = ${nope a b}",
        "x = ${fparse 1+}",
    ] {
        assert!(expand(&mut parse("e.i", bad).unwrap()).is_err(), "{bad}");
    }
}

#[test]
fn brace_commands() {
    let ev = |s: &str| {
        let mut n = parse("b.i", &format!("a = 3\nx = '{s}'")).unwrap();
        expand(&mut n).unwrap();
        n.str("x").unwrap()
    };
    assert_eq!(ev("${enumerate b 1 3}"), "b1 b2 b3");
    assert_eq!(ev("${range 0 6 2}"), "0 2 4");
    assert_eq!(ev("${repeat q 2}"), "q q");
    assert_eq!(ev("${raw u ${a}}"), "u3");
    assert_eq!(ev("${units 1 km -> m}"), "1000");
    assert_eq!(ev("p${a}q ${fparse a^2}"), "p3q 9");
}

/// Found by fuzzing.
#[test]
fn quotes_inside_brace_expressions_survive_rendering() {
    let n = parse("q.i", "e = ${' a}\n").unwrap();
    assert!(n.same_content(&parse("q.i", &format(&n)).unwrap()));
}

#[test]
fn hostile_nesting_is_rejected() {
    assert!(parse("h.i", &"[a]\n".repeat(100_000)).is_err());
    assert!(parse("h.i", &format!("x = {}", "${".repeat(100_000))).is_err());
}

proptest! {
    #[test]
    fn never_panics(s in "[\\[\\]a-z='\"#$\\{\\}\\./: \n!]{0,120}") {
        if let Ok(mut n) = parse("p.i", &s) {
            let _ = expand(&mut n);
        }
    }

    #[test]
    fn canonical_form_is_a_fixed_point(s in "(\\[[a-c]\\]\n|\\[\\]\n|[d-f] = [0-9a-z]{1,3}( #c)?\n|#k\n|\n){0,14}") {
        if let Ok(n) = parse("p.i", &s) {
            let once = format(&n);
            let again = parse("p.i", &once).unwrap();
            prop_assert!(n.same_content(&again));
            prop_assert_eq!(format(&again), once);
        }
    }
}
