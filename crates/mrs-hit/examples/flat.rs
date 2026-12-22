//! Prints `file<TAB>path<TAB>value` for every parameter of the inputs listed on stdin.
fn main() {
    for p in std::io::stdin().lines().map_while(Result::ok) {
        let Ok(root) = mrs_hit::parse_file(std::path::Path::new(&p)) else {
            continue;
        };
        root.walk(&mut |path, n| {
            if n.is_field() {
                println!(
                    "{p}\t{path}\t{}",
                    n.text().unwrap_or_default().replace('\n', " ")
                );
            }
        });
    }
}
