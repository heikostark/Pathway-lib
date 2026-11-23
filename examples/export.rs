//! Export a model as GraphML and GML:
//! `cargo run --release --example export model.json out_dir [species] [ignore_id,...]`
use pathwaykit::{GraphKind, GraphOptions, gml, graphml, read_file};

fn main() -> pathwaykit::Result<()> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let p = read_file(&a[0])?;
    let dir = &a[1];
    let mut o = GraphOptions::default();
    if a.get(2).is_some_and(|k| k == "species") {
        o.kind = GraphKind::Species;
    }
    if let Some(i) = a.get(3) {
        o.ignore = i.split(',').map(str::to_string).collect();
    }
    std::fs::create_dir_all(dir)?;
    graphml::write_file_with(&p, format!("{dir}/graph.graphml"), &o)?;
    gml::write_file_with(&p, format!("{dir}/graph.gml"), &o)?;
    println!("{} -> {dir}/graph.graphml, graph.gml", p.name);
    Ok(())
}
