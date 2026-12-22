//! Reads every file given and reports the ones that fail: a check of the reader on real data.
fn main() {
    let (mut ok, mut bad) = (0, 0);
    for p in std::io::stdin().lines().map_while(Result::ok) {
        match mrs_io::Exodus::read(std::path::Path::new(&p)) {
            Ok(_) => ok += 1,
            Err(e) => {
                bad += 1;
                println!("{e}");
            }
        }
    }
    println!("{ok} read, {bad} failed");
}
