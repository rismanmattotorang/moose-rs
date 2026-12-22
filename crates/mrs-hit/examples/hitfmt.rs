//! Prints the canonical form of an input: `cargo run -p mrs-hit --example hitfmt -- file.i`
fn main() {
    let path = std::env::args().nth(1).expect("usage: hitfmt FILE");
    let text = std::fs::read_to_string(&path).expect("readable file");
    match mrs_hit::parse(&path, &text) {
        Ok(n) => print!("{}", mrs_hit::format(&n)),
        Err(e) => println!("{e}"),
    }
}
