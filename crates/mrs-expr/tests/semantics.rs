//! Rules of FParser that are easy to miss.

use mrs_expr::Expr;

fn eval(text: &str, t: f64) -> f64 {
    Expr::parse(text, &["t"]).unwrap().eval(&[t])
}

#[test]
fn comparisons_have_a_tolerance() {
    let t = 0.1 + 0.2; // 0.30000000000000004
    assert_eq!(eval("if(t<=0.3,1,0)", t), 1.0);
    assert_eq!(eval("if(t>0.3,1,0)", t), 0.0);
    assert_eq!(eval("if(t=0.3,1,0)", t), 1.0);
    assert_eq!(eval("if(t<0.31,1,0)", t), 1.0);
}

#[test]
fn definitions_can_be_repeated() {
    assert_eq!(eval("a:=1; a:=2; b:=3; b", 0.0), 3.0);
    assert_eq!(eval("a:=1; b:=a+1; a:=b+t; a*b", 1.0), 6.0);
}
