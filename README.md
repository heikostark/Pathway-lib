# pathwaykit

**A Rust library for reading, writing, converting, editing, and analyzing biological pathways and metabolic models** in the following formats:

| Format | Read | Write | Notes |
|---|---|---|---|
| **KGML** (KEGG Markup Language) | ✅ | ✅ | KGML 0.7.x, all entry types, relations, reactions, graphics |
| **SBML** | ✅ Level 2 and 3 | ✅ Level 3 Version 1 | incl. FBC package (flux bounds, objective, gene rules), MIRIAM annotations |
| **BioPAX** | ✅ Level 3 (RDF/XML) | ✅ Level 3 | Physical entities, conversions, catalysis, xrefs, compartments, sequences |
| **GPML** (PathVisio / WikiPathways) | ✅ 2007 – 2013a | ✅ 2013a | Drawings are translated into reactions and relations |
| **COBRA JSON** (COBRApy / BiGG) | ✅ | ✅ | via `serde_json` |

All formats are read into **one unified model** (`Pathway`). This allows files to be converted
directly between formats, edited with the same functions, and analyzed with the same algorithms.

> 📘 The complete function reference can be found in **[docs/DOCUMENTATION.md](docs/DOCUMENTATION.md)**.

---

## Table of Contents

1. [Features](#features)
2. [Installation](#installation)
3. [Quickstart](#quickstart)
4. [The Unified Model](#the-unified-model)
5. [Formats Overview](#formats-overview)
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

- **Input/Output** in five formats, with automatic format detection (`read_str`, `read_file`)
  and direct conversion (`convert`, `write_string`).
- **Unified model** with entities (metabolites, genes, proteins, complexes, groups, maps),
  reactions (stoichiometry, modifiers, flux bounds, objective function, gene rules), relations,
  compartments, cross-references (`Xref`), and layout information. The model is `serde`-serializable
  and can be saved as JSON.
- **Editing** with consistent reference maintenance: adding, removing, and renaming entities,
  reactions, and compartments; modifying stoichiometry and modifiers; reversing reactions or
  splitting them into forward/reverse reactions; setting flux bounds and objectives; gene and
  reaction knockouts; removing orphans; extracting sub-pathways; merging and prefixing pathways.
- **Graph analysis** (`petgraph`): bipartite graph and species graph, shortest paths, components,
  cycles, network expansion ("scope"), dead-end metabolites.
- **Linear algebra** (`sprs`, `nalgebra`): sparse stoichiometric matrix, rank, null space
  (steady-state modes), conservation relations, net rates.
- **Optimization** (`good_lp`): Flux Balance Analysis (FBA), Flux Variability Analysis (FVA),
  knockout scans for reactions and genes, essential reactions.
- **Sequences and chemistry** (`bio`, `bio_files`): attaching FASTA sequences to genes and
  exporting them, GC content, molecular formula and mass from SDF files.
- **Robust**: no panics on malformed or tampered inputs (fuzz-tested), bounded nesting depth,
  clear error types.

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

The LP solver uses the **pure Rust backend `microlp`**. No C or C++ compiler is required. For
notes on very large models, see [Limitations](#limitations).

## Quickstart

```rust
use pathwaykit::{Format, read_file, write_string};

fn main() -> pathwaykit::Result<()> {
    // Format is detected automatically (KGML, SBML, BioPAX, GPML, or COBRA JSON)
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

A complete, runnable example (building a model, analysis, knockout, conversion) is available in
`examples/quickstart.rs`:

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

## The Unified Model

```text
Pathway
├── id, name, title, organism, source (Format)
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

Format-specific information that lacks a dedicated field (such as the original KGML type
`ortholog`) is preserved in `extra` and restored when writing back to the same format.

## Formats Overview

| Model Concept | KGML | SBML | BioPAX L3 | GPML | COBRA JSON |
|---|---|---|---|---|---|
| Entity | `entry` | `species` / `fbc:geneProduct` | `SmallMolecule`, `Protein`, `Dna`, `Rna`, `Complex`, `PhysicalEntity` | `DataNode`, `Group`, `Label` | `metabolites`, `genes` |
| Reaction | `reaction` | `reaction` | `BiochemicalReaction` / `Conversion` | Line between metabolites | `reactions` |
| Modifier | Enzyme entry (`reaction` attribute) | `modifierSpeciesReference` | `Catalysis` / `Control` | Catalysis arrow on anchor | – |
| Relation | `relation` (+ `subtype`) | – | – | Remaining lines | – |
| Stoichiometry | – (always 1) | ✅ | ✅ (`Stoichiometry`) | – (always 1) | ✅ |
| Flux bounds / Objective | – | ✅ (FBC) | – | – | ✅ |
| Gene rule | – | ✅ (FBC) | – | – | ✅ |
| Compartment | – | ✅ | `CellularLocationVocabulary` | – | ✅ |
| Layout | `graphics` | – | – | ✅ | – |
| Xrefs | from KEGG names | `bqbiol:is` (identifiers.org) | `UnificationXref` | `Xref` | `annotation` |

When converting, information that the target format cannot represent is lost (e.g., KGML
relations when writing SBML). Details for each format can be found in the
[Documentation](docs/DOCUMENTATION.md#6-formats-in-detail).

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

All modifications validate their arguments and return an `Error` on failure (unknown or duplicate
IDs, invalid bounds) without leaving the pathway partially modified. `merge` is atomic.

## Analysis

```rust
use pathwaykit::{fba::{FbaOptions, fba, fva}, graph, stoich::StoichMatrix};

# fn demo(p: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
let opts = FbaOptions::default();
let result = fba(p, &opts)?;                       // optimal objective value + fluxes
let ranges = fva(p, &opts, 1.0)?;                  // min/max of each reaction at optimum
let route  = graph::shortest_path(p, "A", "C", &["ATP", "H2O"]);
let s      = StoichMatrix::from_pathway(p);
println!("Rank {}, steady-state modes {}", s.rank(), s.null_space().ncols());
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
| `sprs` | Sparse stoichiometric matrix |
| `nalgebra` | Dense matrices, rank, eigendecomposition for null spaces |
| `good_lp` (`microlp`) | Linear programs for FBA/FVA |
| `bio` (rust-bio) | FASTA I/O, GC content |
| `bio_files` | SDF parser (formula and mass) |
| `thiserror` | Error types |

```text
 File ──► kgml / sbml / biopax / gpml / cobra_json ──► Pathway ──► edit / graph / stoich / fba / seq
                                                          │
 File ◄── write_string(format) ◄──────────────────────────┘
```

## Quality Assurance

- **34 tests** and one doctest: roundtrips, conversions across all formats, edge cases,
  editing functions, analyses, regression tests for discovered bugs.
- **Real-world files**: six KEGG KGML files (various organisms and pathway types), one
  WikiPathways GPML file, and the **RECON1** model (SBML 14.5 MB and COBRA JSON, 2,766
  metabolites, 1,905 genes, 3,741 reactions; both files yield the exact same model).
- **Numerical cross-checking**: FBA/FVA/rank validated against `scipy` (HiGHS) on 40 random
  networks and RECON1 — zero discrepancies.
- **Fuzzing**: nearly 1,000 truncated or tampered inputs, zero panics.

```bash
cargo test                                   # all tests
cargo run --release --example fuzz tests/data   # robustness check
cargo run --release --example check file.xml    # read file, validate, write to all formats
```

## Performance

Benchmarks in release build for RECON1 (3,741 reactions):

| Operation | Duration (approx.) |
|---|---|
| Read SBML (14.5 MB) | 0.4 – 0.7 s |
| Read COBRA JSON (4 MB) | 0.07 – 0.16 s |
| FBA (`microlp`) | 0.6 – 1.1 s |

## Limitations

- **Interpretation rather than 1:1 mapping**: KGML and GPML are drawings and contain no
  stoichiometry; it is assumed to be 1. When writing to formats without relations (SBML, BioPAX,
  COBRA JSON), KGML relations are lost.
- **SBML**: Kinetic laws, rules, events, and units are not evaluated. A gene appearing in a gene
  rule is written as `fbc:geneProduct` and cannot simultaneously be a modifier.
- **BioPAX**: Level 3 and RDF/XML only. Level 2 is rejected with an error.
- **GPML**: Shapes, states, infobox, and embedded BioPAX are not imported. Written GPML 2013a
  files have only been verified by re-parsing, not validated against the XSD or opened in PathVisio.
- **FBA**: In rare cases, the `microlp` solver may falsely report "infeasible" with very large
  bounds (e.g., ±999999 in BiGG models). Workaround: `FbaOptions::bound_cap` (e.g., `Some(1e5)`);
  this can change the optimum if the bound is actually reached. For very large models, a more
  robust solver (such as HiGHS via `good_lp`) is recommended.
- **Null space** and **conservation relations** use dense eigendecomposition and are intended for
  small to medium-sized networks, not genome-scale models.
- **Molecular formula from SDF** counts only explicitly specified atoms (implicit hydrogens are
  omitted).
- **License**: not yet specified.

## Project Structure

```text
pathwaykit/
├── Cargo.toml
├── README.md                 this file
├── docs/
│   └── DOCUMENTATION.md      complete function and format reference
├── src/
│   ├── lib.rs                entry point, format detection, conversion
│   ├── model.rs              unified data model
│   ├── error.rs              error type
│   ├── xml.rs                XML tree built on quick-xml
│   ├── kgml.rs  sbml.rs  biopax.rs  gpml.rs  cobra_json.rs     formats
│   ├── edit.rs               editing functions
│   ├── graph.rs              petgraph analyses
│   ├── stoich.rs             stoichiometric matrix, null spaces
│   ├── fba.rs                FBA, FVA, knockouts
│   └── seq.rs                FASTA and SDF
├── tests/                    integration tests and test data (tests/data)
└── examples/                 quickstart, check, fuzz, recon, recon_fba, xcheck
```