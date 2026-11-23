//! Print the metadata of a file: `cargo run --release --example meta datei`
fn main() -> pathwaykit::Result<()> {
    for f in std::env::args().skip(1) {
        let p = pathwaykit::read_file(&f)?;
        println!("== {f}\nname={:?} title={:?} organism={:?} source={:?}\n{:#?}", p.name, p.title, p.organism, p.source, p.meta);
    }
    Ok(())
}
