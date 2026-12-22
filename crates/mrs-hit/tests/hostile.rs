//! Small inputs that must not exhaust the stack or the memory.

#[test]
fn deep_paths_are_errors() {
    let path = "a/".repeat(200_000);
    for text in [format!("{path}x=1"), format!("[{path}b]\n[]")] {
        let e = mrs_hit::parse("x.i", &text).unwrap_err();
        assert!(e.message.contains("nested too deeply"), "{e}");
    }
}

#[test]
fn expansion_is_bounded() {
    let mut text = String::from("a0 = 0123456789\n");
    for i in 0..12 {
        let r = format!("${{a{i}}}").repeat(10);
        text += &format!("a{} = '{r}'\n", i + 1);
    }
    let mut n = mrs_hit::parse("x.i", &text).unwrap();
    let e = mrs_hit::expand(&mut n).unwrap_err();
    assert!(e.message.contains("too much text"), "{}", &e.message[..80]);
}

#[test]
fn brace_values_with_quotes_survive_rendering() {
    for v in ["${raw a \" b}", "${raw a ' b}", "\"\"", "${raw a\\ }"] {
        let text = mrs_hit::format(&mrs_hit::parse("x.i", &format!("a = {v}\n")).unwrap());
        let again = mrs_hit::parse("x.i", &text).unwrap();
        assert_eq!(text, mrs_hit::format(&again));
    }
}

#[test]
fn long_strings_are_not_split_inside_an_escape() {
    for n in 85..100 {
        let text = format!("a = \"{}\\\"{}\"\n", "x".repeat(n), "y".repeat(90));
        let shown = mrs_hit::format(&mrs_hit::parse("x.i", &text).unwrap());
        let again = mrs_hit::parse("x.i", &shown).unwrap();
        assert_eq!(shown, mrs_hit::format(&again));
    }
}
