# pathwaykit

**A Rust library for reading, writing, converting, editing, and analyzing biological pathways and metabolic models** in the following formats:

| Format | Read | Write | Notes |
|---|---|---|---|
| **KGML** (KEGG Markup Language) | ✅ | ✅ | KGML 0.7.x, all entry types, relations, reactions, graphics |
| **SBML** | ✅ Level 2 and 3 | ✅ Level 3 Version 1 | incl. FBC package (flux bounds, objective function, gene rules), MIRIAM annotations |
| **BioPAX** | ✅ Level 3 (RDF/XML) | ✅ Level 3 | Physical Entities, conversions, catalysis, xrefs, compartments, sequences |
| **GPML** (PathVisio / WikiPathways) | ✅ 2007 – 2013a | ✅ 2013a | Drawings are translated into reactions and relations |
| **COBRA JSON** (COBRApy / BiGG) | ✅ | ✅ | via `serde_json` |
| **MATLAB MAT** (COBRA Toolbox, Level 5) | ✅ | – | Model struct with `S`, `rxns`, `mets`, …; uncompressed and `miCOMPRESSED` |
| **GraphML** | – | ✅ | for Cytoscape, Gephi, yEd, NetworkX, igraph; bipartite or species graph |
| **GML** | – | ✅ | Graph Modelling Language, same graphs as GraphML, 7-bit clean |

**Format detection** uses the document header, not just the root name: KGML by its `DOCTYPE` (`www.genome.jp/kegg/xml/KGML…`), GPML by its namespace (`genmapp.org/GPML/…`, `pathvisio.org/GPML/…`), SBML and BioPAX by their namespaces. An unrelated XML file with a root `pathway`/`Pathway` is reported as `Unknown`. `detect_format_bytes` also handles gzip and MAT input; `detect_format_info` returns the header version, warnings (e.g. SBML Level 1, BioPAX Level 2) and the evidence (details in the documentation).

All formats can also be read when **gzip-compressed** (`.xml.gz`, `.json.gz`, `.mat.gz`); `read_file` and `read_bytes` detect this automatically.

All formats are read into **a common model** (`Pathway`). This allows files to be converted directly between formats, edited with the same functions, and analyzed using the same algorithms.

> 📘 The complete function reference can be found in **[docs/DOCUMENTATION.md](docs/DOCUMENTATION.md)**.

---

## Table of Contents

1. [Features](#features)
2. [Installation](#installation)
3. [Quickstart](#quickstart)
4. [The Common Model](#the-common-model)
5. [Formats at a Glance](#formats-at-a-glance)
6. [Editing Pathways](#editing-pathways)
7. [Analysis](#analysis)
8. [Sequences and Chemistry](#sequences-and-chemistry)
9. [Architecture and Crates Used](#architecture-and-crates-used)
10. [Quality Assurance](#quality-assurance)
11. [Performance](#performance)
12. [Limitations](#limitations)
13. [Project Structure](#project-structure)

---

## Features

- **Input/Output** in five formats as well as MATLAB MAT files (read-only), GraphML and GML (write-only), and gzip, with automatic format detection (`read_str`, `read_file`) and direct conversion (`convert`, `write_string`).
- **Common Model** with metadata (description, version, dates, authors, license, data source, links) as well as entities (metabolites, genes, proteins, complexes, groups, maps), reactions (stoichiometry, modifiers, flux bounds, objective function, gene rules), relations, compartments, cross-references (`Xref`), and layout information. The model implements `serde` and can be saved as JSON.
- **Editing** with consistent reference maintenance: adding, removing, and renaming entities, reactions, and compartments; modifying stoichiometry and modifiers; reversing reactions or splitting them into forward/reverse reactions; setting flux bounds and objective functions; gene and reaction knockouts; removing orphans; extracting sub-pathways; merging pathways and adding prefixes.
- **Graph Analysis** (`petgraph`): bipartite graph and species graph, shortest paths, components, cycles, network expansion ("scope"), dead-end metabolites.
- **Linear Algebra** (`sprs`, `nalgebra`): sparse stoichiometry matrix, rank, null space (steady-state modes), conservation relations, net rates.
- **Optimization** (`good_lp`): Flux Balance Analysis (FBA), Flux Variability Analysis (FVA), knockout scans for reactions and genes, essential reactions.
- **Sequences and Chemistry** (`bio`, `bio_files`): attaching FASTA sequences to genes and exporting them, GC content, molecular formula, and mass from SDF files.
- **Robust**: no panics on malformed or manipulated inputs (fuzz-tested), bounded nesting depth, clear error types.

## Installation

The library is a standard Cargo project (Rust ≥ 1.85, Edition 2024).

```toml
[dependencies]
pathwaykit = { path = "path/to/pathwaykit" }
```

Build and test:

```bash
cargo build --release
cargo test
cargo run --release --example quickstart
```

The **pure Rust backend `microlp`** is used for the LP solver. No C or C++ compiler is required. Notes on very large models can be found under [Limitations](#limitations).

## Quickstart

```rust
use pathwaykit::{Format, read_file, write_string};

fn main() -> pathwaykit::Result<()> {
    // Format is detected automatically from the header (KGML, SBML, BioPAX, GPML, COBRA JSON, …)
    let mut pathway = read_file("hsa00010.xml")?;
    println!("{}: {} entities, {} reactions",
        pathway.name, pathway.entities.len(), pathway.reactions.len());

    // Edit
    pathway.knockout_reaction("rn:R00299")?;

    // Write to another format
    std::fs::write("hsa00010.sbml", write_string(&pathway, Format::Sbml)?)?;
    Ok(())
}
```

A complete, runnable example (building a model, analyzing, knockout, conversion) is located in `examples/quickstart.rs`:

```text
$ cargo run --release --example quickstart
max flux          : 10.0
R3 flux range     : (0.0, 4.0)
essential         : ["EX_A", "EX_C", "R1", "R2"]
path A -> C       : Some([("A", None), ("C", Some("R3"))])
S (3, 5), rank 3, steady-state modes 2
blocked by g1 KO  : ["R1"]
max flux after KO : 4.0
SBML roundtrip    : 5 reactions
BioPAX document   : 3464 bytes
```

## The Common Model

```text
Pathway
├── id, name, title, organism, source (Format)
├── meta         : Metadata              description, version, created, last_modified, authors,
│                                        maintainer, email, license, data_source, link, image,
│                                        xrefs, comments
├── compartments : Vec<Compartment>      id, name, size
├── entities     : Vec<Entity>           id, name, kind, compartment, charge, boundary,
│                                        xrefs, graphics, components, formula, mass, sequence
├── reactions    : Vec<Reaction>         id, name, reversible, reactants, products (StoichRef),
│                                        modifiers, lower/upper_bound, objective, gene_rule, xrefs
├── relations    : Vec<Relation>         from, to, kind, subtypes   (e.g., KGML PPrel/ECrel)
├── parameters   : BTreeMap<String,f64>  global numeric parameters (SBML)
└── extra        : BTreeMap<String,String> format-specific additional information
```

`EntityKind`: `Compound`, `Gene`, `Rna`, `Protein`, `Enzyme`, `Complex`, `Group`, `Map`, `Other`.

Format-specific information that does not have its own dedicated field (for example, the original KGML type `ortholog`) is stored in `extra` and restored when writing back to the same format.

## Formats at a Glance

| Model Concept | KGML | SBML | BioPAX L3 | GPML | COBRA JSON |
|---|---|---|---|---|---|
| Entity | `entry` | `species` / `fbc:geneProduct` | `SmallMolecule`, `Protein`, `Dna`, `Rna`, `Complex`, `PhysicalEntity` | `DataNode`, `Group`, `Label` | `metabolites`, `genes` |
| Reaction | `reaction` | `reaction` | `BiochemicalReaction` / `Conversion` | Line between metabolites | `reactions` |
| Modifier | Enzyme entry (`reaction` attribute) | `modifierSpeciesReference` | `Catalysis` / `Control` | Catalysis arrow on anchor | – |
| Relation | `relation` (+ `subtype`) | – | – | remaining lines | – |
| Stoichiometry | – (always 1) | ✅ | ✅ (`Stoichiometry`) | – (always 1) | ✅ |
| Flux bounds / Objective | – | ✅ (FBC) | – | – | ✅ |
| Gene rule | – | ✅ (FBC) | – | – | ✅ |
| Compartment | – | ✅ | `CellularLocationVocabulary` | – | ✅ |
| Layout | `graphics` | – | – | ✅ | – |
| Xrefs | from KEGG names | `bqbiol:is` (identifiers.org) | `UnificationXref` | `Xref` | `annotation` |

When converting, information that the target format cannot represent is lost (e.g., KGML relations when writing SBML). Details on each format can be found in the [Documentation](docs/DOCUMENTATION.md#6-formats-in-detail).

## Metatool, Elementary Modes, Layout and Styling (0.8)

* **Metatool** (`Format::Metatool`, module `metatool`): reads and writes the input files of
  [Metatool](https://pinguin.biologie.uni-jena.de/bioinformatik/networks/metatool/metatool5.1/metatool5.1.html)
  (`-ENZREV`, `-ENZIRREV`, `-METINT`, `-METEXT`, `-CAT`; comments, fractions, decimals).
  `read_str` / `read_file` detect it automatically. External metabolites become entities with
  `boundary = true`. `metatool::write` also returns warnings about information that had to be
  invented or dropped (open reactions, blocked reactions).
* **Elementary modes** (`efm::compute`): minimal steady-state flux patterns (tableau algorithm with
  the combinatorial adjacency test; reversible reactions are split, futile cycles removed). Returns
  the flux vectors and the net conversion of the boundary species of every mode.
* **Layout** (`layout`): layered layout for acyclic networks, force-directed layout for cycles,
  layout from file coordinates, `place_missing` for edited networks and `align` to turn a map
  horizontally / vertically. Uses the small `geom::{Point, Rect}` types, no GUI toolkit.
* **Routing** (`routing`): straight, right-angle, stepped, curved and obstacle-avoiding (`Smart`)
  lines between two points.
* **Palettes** (`palette`): ready-made colours per entity kind (Distinct, KEGG, SBML, WikiPathways,
  Escher, colour-blind safe, grayscale) as plain RGB triples.
* **Styles** (`style`): graphical properties of single elements (colours, shape, size, label
  placement, visibility) stored in `extra`.
* **KEGG map sets** (`keggset`): merges the KGML files of one map number (`hsa`, `ko`, `ec`, `rn`) into
  one pathway.
* **Helpers**: `genes` (gene rules, gene deletion with dependent reactions), `gzip_bytes`, `gunzip_text`.

## Resolving KEGG Names

KGML only contains identifiers. Using the KEGG flatfiles (`compound`, `glycan`, `reaction`, `enzyme`, plain or `.gz`), names, synonyms, formulas, masses, EC numbers, xrefs, and stoichiometry from the reaction equations are loaded:

```rust
use pathwaykit::{KeggDb, ResolveOptions, read_file};

# fn demo() -> pathwaykit::Result<()> {
let db = KeggDb::from_files(&["compound", "glycan", "reaction", "enzyme"])?;
let mut p = read_file("hsa00010.xml")?;
let report = p.resolve_kegg_names(&db, &ResolveOptions::default());
println!("{}", p.entity("40").unwrap().label());       // "Acetate" instead of "cpd:C00033"
println!("not found: {:?}", report.unresolved_entities);
# Ok(()) }
```

The identifiers are preserved (KGML is written back unchanged); SBML, BioPAX, GPML, COBRA JSON, GraphML, and GML use the human-readable name. This also works for models with KEGG xrefs (BiGG/COBRA).

## Graph Export (GraphML and GML)

```rust
use pathwaykit::{GraphKind, GraphOptions, Format, gml, graphml, read_file, write_string};

# fn demo() -> pathwaykit::Result<()> {
let p = read_file("e_coli_core.json.gz")?;
std::fs::write("net.graphml", write_string(&p, Format::GraphMl)?)?;   // bipartite graph
// Species graph without currency metabolites
let opts = GraphOptions { kind: GraphKind::Species, ignore: vec!["atp_c".into(), "h2o_c".into()], relations: true };
gml::write_file_with(&p, "species.gml", &opts)?;
# Ok(()) }
```

Both formats contain all node and edge attributes (name, type, compartment, formula, flux bounds, gene rule, coordinates, stoichiometry, …) as well as the pathway metadata. They are write-only output formats and cannot be read.

## Editing Pathways

```rust
use pathwaykit::{Entity, EntityKind, Reaction, StoichRef};

# fn demo(p: &mut pathwaykit::Pathway) -> pathwaykit::Result<()> {
p.add_entity(Entity::new("D", "Metabolite D", EntityKind::Compound))?;

let mut r = Reaction::new("R4", false);
r.reactants.push(StoichRef::new("C", 1.0));
r.products.push(StoichRef::new("D", 2.0));
p.add_reaction(r)?;

p.rename_entity("D", "D_new")?;          // updates all references, including in gene rules
p.set_bounds("R4", Some(0.0), Some(50.0))?;
let (fwd, rev) = p.split_reversible("R2")?;
let sub = p.subpathway(&["R1", "R2"])?;  // subnetwork with all referenced entities
# Ok(()) }
```

All modifications validate their arguments and return an `Error` on failure (unknown or duplicate IDs, invalid bounds) without leaving the pathway half-modified. `merge` is atomic.

## Analysis

```rust
use pathwaykit::{fba::{FbaOptions, fba, fva}, graph, stoich::StoichMatrix};

# fn demo(p: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
let opts = FbaOptions::default();
let result = fba(p, &opts)?;                       // optimal objective value + fluxes
let ranges = fva(p, &opts, 1.0)?;                  // min/max of each reaction at optimum
let route  = graph::shortest_path(p, "A", "C", &["ATP", "H2O"]);
let s      = StoichMatrix::from_pathway(p);
println!("Rank {}, Steady-state modes {}", s.rank(), s.null_space().ncols());
# Ok(()) }
```

## Sequences and Chemistry

```rust
# fn demo(p: &mut pathwaykit::Pathway) -> pathwaykit::Result<()> {
let file = std::io::BufReader::new(std::fs::File::open("genes.fasta")?);
let n = p.attach_fasta(file)?;                     // match sequences by IDs/names
p.attach_sdf("glc", &std::fs::read_to_string("glucose.sdf")?)?;   // formula and mass
p.write_fasta(std::fs::File::create("out.fasta")?)?;
# Ok(()) }
```

## Architecture and Crates Used

| Crate | Usage |
|---|---|
| `quick-xml` | XML parser and writer; custom lightweight tree layer (`xml.rs`) for KGML, SBML, BioPAX, and GPML |
| `serde`, `serde_json` | JSON serialization of the model, COBRA JSON format |
| `petgraph` | Graphs, shortest paths, components, strongly connected components |
| `sprs` | Sparse stoichiometry matrix |
| `nalgebra` | Dense matrices, rank, eigendecomposition for null spaces |
| `good_lp` (`microlp`) | Linear programs for FBA/FVA |
| `bio` (rust-bio) | FASTA input/output, GC content |
| `bio_files` | SDF parser (formula and mass) |
| `flate2` | gzip and zlib decompression (`.gz`, MAT files) |
| `thiserror` | Error types |

```text
 File ──► kgml / sbml / biopax / gpml / cobra_json ──► Pathway ──► edit / graph / stoich / fba / seq
                                                          │
 File ◄── write_string(format) ◄──────────────────────────┘
```

## Quality Assurance

- **65 tests** and one doctest: roundtrips, conversions between all formats, edge cases, editing functions, analyses, regression tests for discovered bugs.
- **KEGG**: the four glycolysis maps (`ec`, `hsa`, `ko`, `rn` 00010) are read completely (entries, relations, reactions); the flatfiles `compound`/`glycan`/`reaction`/`enzyme` are parsed and verified against an independent count.
- **e_coli_core** (BiGG) as JSON, SBML, and MAT, both plain and `.gz`: all six files yield the exact same model (72 metabolites, 137 genes, 95 reactions, FBA optimum 0.873922); the MAT matrix matches scipy.
- **Real-world files**: six KEGG KGML files (different organisms and pathway types), one WikiPathways GPML file, and the **RECON1** model (SBML 14.5 MB and COBRA JSON, 2766 metabolites, 1905 genes, 3741 reactions; both files yield the same model).
- **Numerical cross-check**: FBA/FVA/rank compared against `scipy` (HiGHS) on 40 random networks and on RECON1 – no deviations.
- **Fuzzing**: nearly 1,000 truncated or manipulated inputs, zero panics.

```bash
cargo test                                   # all tests
cargo run --release --example fuzz tests/data   # robustness check
cargo run --release --example check file.xml    # read file, validate, write to all formats
```

## Performance

Benchmarks in release build for RECON1 (3741 reactions):

| Operation | Duration (approx.) |
|---|---|
| Read SBML (14.5 MB) | 0.4 – 0.7 s |
| Read COBRA JSON (4 MB) | 0.07 – 0.16 s |
| FBA (`microlp`) | 0.6 – 1.1 s |

## Limitations

- **Interpretation instead of 1:1 mapping**: KGML and GPML are drawings and do not contain stoichiometry; it is assumed to be 1. When writing to formats without relations (SBML, BioPAX, COBRA JSON), KGML relations are lost.
- **SBML**: Kinetic laws, rules, events, and units are not evaluated. A gene appearing in a gene rule is written as `fbc:geneProduct` and cannot simultaneously be a modifier.
- **KEGG names**: only identifiers present in the loaded flatfiles (`ko:` and gene identifiers have no database; genes receive the symbol from the map as a fallback).
- **MAT**: read-only, Level 5 only (`-v5`/`-v7`); MAT v7.3 (HDF5) is rejected. Gene names are missing in MAT files (only IDs).
- **BioPAX**: Level 3 and RDF/XML only. Level 2 is rejected with an error message.
- **GPML**: Shapes, states, infobox, and embedded BioPAX are not imported. The written GPML-2013a file was only verified by re-reading it, not validated against the XSD or opened in PathVisio.
- **FBA**: The `microlp` solver may occasionally falsely report "infeasible" for very large bounds (e.g., ±999999 in BiGG models). Workaround: `FbaOptions::bound_cap` (e.g., `Some(1e5)`); this may alter the optimum if the bound is actually reached. For very large models, a more robust solver (e.g., HiGHS via `good_lp`) is preferable.
- **Null space** and **conservation relations** use a dense eigendecomposition and are intended for small to medium-sized networks, not genome-scale models.
- **Molecular formula from SDF** counts only explicitly specified atoms (implicit hydrogens are omitted).
- **License**: MIT.

## Project Structure

```text
pathwaykit/
├── Cargo.toml
├── README.md                 this file
├── docs/
│   └── DOCUMENTATION.md      complete function and format reference
├── src/
│   ├── lib.rs                entry point, conversion, `read_*`/`write_*`
│   ├── detect.rs             format detection from DOCTYPE / namespaces
│   ├── model.rs              common data model
│   ├── error.rs              error type
│   ├── xml.rs                XML tree based on quick-xml
│   ├── kgml.rs  sbml.rs  biopax.rs  gpml.rs  cobra_json.rs  mat.rs   formats
│   ├── graphml.rs  gml.rs  export.rs   graph export (GraphML, GML)
│   ├── keggdb.rs             KEGG flatfiles and name resolution
│   ├── edit.rs               editing functions
│   ├── graph.rs              petgraph analyses
│   ├── stoich.rs             stoichiometry matrix, null spaces
│   ├── fba.rs                FBA, FVA, knockouts
│   └── seq.rs                FASTA and SDF
├── tests/                    integration tests and test data (tests/data)
└── examples/                 quickstart, check, compare, meta, export, resolve, fuzz, recon, recon_fba, xcheck
```
