# pathwaykit – Documentation

Complete reference of all public types and functions. For an overview, see the
[README](../README.md). All examples are runnable with `use pathwaykit::…`; a complete,
coherent example can be found in `examples/quickstart.rs`.

## Contents

1. [Concepts](#1-concepts)
2. [Input and Output (`lib.rs`)](#2-input-and-output)
3. [The Model (`model`)](#3-the-model)
4. [Error Handling (`error`)](#4-error-handling)
5. [Editing (`edit`)](#5-editing)
6. [Formats in Detail](#6-formats-in-detail)
7. [Graph Analysis (`graph`)](#7-graph-analysis)
8. [Stoichiometry (`stoich`)](#8-stoichiometry)
9. [Optimization (`fba`)](#9-optimization)
10. [Sequences and Chemistry (`seq`)](#10-sequences-and-chemistry)
11. [XML Tree (`xml`)](#11-xml-tree)
12. [Recipes](#12-recipes)
13. [Limitations and FAQ](#13-limitations-and-faq)

---

## 1. Concepts

**One model for all formats.** Every file is read into a `Pathway` and can be written from there
into any format. The model is deliberately a union set: KGML and GPML provide layout and
relations, SBML and COBRA JSON provide stoichiometry, flux bounds, and gene rules, while BioPAX
provides xrefs, sequences, and catalysis.

**IDs.** Entities, reactions, and compartments share a common ID space; an ID may only occur
once (`Error::DuplicateId`). The functions in `edit` keep all references consistent.

**Metabolite, gene, enzyme.** Genes and enzymes are entities (`EntityKind::Gene`, `Enzyme`, …). In
reactions, they appear as *modifiers* (`Reaction::modifiers`) or—when using gene rules—via the
`gene_rule` string.

**Flux bounds.** `lower_bound`/`upper_bound` are `Option<f64>`. `None` means "unset";
`Reaction::bounds(default_bound)` resolves this (reversible: `-default…+default`, otherwise `0…default`).

---

## 2. Input and Output

Free functions at the crate root.

| Function | Description |
|---|---|
| `detect_format(xml: &str) -> Result<Format>` | Detects the format from the root element (`pathway` → KGML, `sbml`, `rdf:RDF` → BioPAX, GPML `Pathway`) or from JSON content. |
| `read_str(xml: &str) -> Result<Pathway>` | Reads a string; the format is detected automatically. |
| `read_file(path) -> Result<Pathway>` | Like `read_str`, but reads from a file. |
| `write_string(p: &Pathway, format: Format) -> Result<String>` | Serializes into the desired format. |
| `write_file(p, path, format) -> Result<()>` | Writes directly to a file. |
| `convert(xml: &str, to: Format) -> Result<String>` | Shorthand: reads, then writes into `to`. |

`Format` has the values `Kgml`, `Sbml`, `BioPax`, `CobraJson`, `Gpml`, and `Unknown` (only valid as
`Pathway::source`, not for writing).

```rust
use pathwaykit::{Format, read_file, write_file, convert};

fn main() -> pathwaykit::Result<()> {
    let p = read_file("hsm00300.xml")?;               // KGML
    write_file(&p, "hsm00300.sbml", Format::Sbml)?;
    write_file(&p, "hsm00300.owl",  Format::BioPax)?;
    let gpml = convert(&std::fs::read_to_string("hsm00300.xml")?, Format::Gpml)?;
    println!("{} bytes GPML", gpml.len());
    Ok(())
}
```

Each format module also provides `read_str`, `read_file`, `write_string`, and `write_file`
(`pathwaykit::kgml::read_str(…)`, etc.) when the format is known and detection is not needed.
The model itself can be saved as JSON using `Pathway::to_json` / `Pathway::from_json` (not to be
confused with the COBRA JSON format).

---

## 3. The Model

### `Pathway`

| Field | Type | Meaning |
|---|---|---|
| `id`, `name` | `String` | Identifiers |
| `title` | `Option<String>` | Display name |
| `organism` | `Option<String>` | e.g., KEGG code `hsa` |
| `source` | `Format` | Source format |
| `compartments` | `Vec<Compartment>` | |
| `entities` | `Vec<Entity>` | |
| `reactions` | `Vec<Reaction>` | |
| `relations` | `Vec<Relation>` | |
| `parameters` | `BTreeMap<String, f64>` | Global parameters (SBML) |
| `extra` | `BTreeMap<String, String>` | Format-specific additional values (see 3.7) |

Methods:

| Method | Description |
|---|---|
| `Pathway::new(id, name)` | Empty model |
| `entity(id)`, `entity_mut(id)` | Lookup; returns `Option<&Entity>` or `Option<&mut Entity>` |
| `reaction(id)`, `reaction_mut(id)` | Same for reactions |
| `compartment(id)` | Lookup by compartment |
| `validate() -> Result<()>` | Checks for duplicate IDs and verifies all references (reaction participants, modifiers, compartments, components, relations) |
| `to_json() -> Result<String>` / `from_json(&str)` | Model ↔ JSON |

Direct modifications to the public fields are possible, but bypass the checks in
[`edit`](#5-editing); call `validate()` afterward.

### `Entity`

| Field | Type | Meaning |
|---|---|---|
| `id`, `name` | `String` | ID and name (in KGML: KEGG identifiers such as `cpd:C00031`, space-separated) |
| `kind` | `EntityKind` | Kind |
| `compartment` | `Option<String>` | Compartment ID |
| `initial_amount` | `Option<f64>` | Initial amount/concentration (SBML) |
| `charge` | `Option<i32>` | Charge |
| `boundary` | `bool` | Boundary condition (ignored in mass balances) |
| `xrefs` | `Vec<Xref>` | Database cross-references |
| `graphics` | `Option<Graphics>` | Layout |
| `components` | `Vec<String>` | Members of complexes/groups |
| `formula` | `Option<String>` | Molecular formula |
| `mass` | `Option<f64>` | Mass |
| `sequence` | `Option<String>` | Sequence (DNA/RNA/protein) |
| `extra` | `BTreeMap<String, String>` | Additional values |

Constructor: `Entity::new(id, name, kind)`.

`EntityKind`: `Compound` (default), `Gene`, `Rna`, `Protein`, `Enzyme`, `Complex`, `Group`, `Map`,
`Other`.

### `Reaction` and `StoichRef`

| Field | Type | Meaning |
|---|---|---|
| `id`, `name` | `String` | |
| `reversible` | `bool` | |
| `reactants`, `products` | `Vec<StoichRef>` | Participants with `entity: String` and `stoichiometry: f64` |
| `modifiers` | `Vec<String>` | Entities without mass turnover (enzymes, genes) |
| `lower_bound`, `upper_bound` | `Option<f64>` | Flux bounds |
| `objective` | `f64` | Objective function coefficient (0 = not involved) |
| `gene_rule` | `Option<String>` | Boolean rule, e.g., `(g1 and g2) or g3` |
| `xrefs` | `Vec<Xref>` | |
| `extra` | `BTreeMap<String, String>` | |

Constructors and methods: `Reaction::new(id, reversible)`, `StoichRef::new(entity, coefficient)`,
`Reaction::bounds(default_bound) -> (f64, f64)`.

### `Relation`

`from`, `to` (entity IDs), `kind: String` (e.g., `PPrel`, `ECrel`, `mim-catalysis`), and
`subtypes: Vec<(String, String)>` (name/value pairs, e.g., `("activation", "-->")`).

### `Compartment`, `Xref`, `Graphics`

* `Compartment { id, name, size: Option<f64> }`
* `Xref { db, id }` with `Xref::new(db, id)`; `db` follows identifiers.org conventions where possible
  (`kegg.compound`, `chebi`, `ncbigene`, `uniprot` …).
* `Graphics { label, x, y, width, height, shape, fg_color, bg_color }` (pixel coordinates)

### 3.7 Keys in `extra`

These values are read, restored when writing back to the same format, and ignored during
conversion if the target format does not support them.

| Format | Object | Key |
|---|---|---|
| KGML | Pathway | `kgml_<attribute>` (e.g., `kgml_org`, `kgml_number`, `kgml_link`) |
| KGML | Entity | `kgml_type` (original type, e.g., `ortholog`), `kgml_<attribute>` |
| KGML | Reaction | `kgml_entry` |
| SBML | Pathway | `sbml_level_version`, `sbml_objective_sense` (`maximize`/`minimize`) |
| SBML | Entity | `sbml_initial` (`concentration`), `fbc_label` |
| BioPAX | Reaction | `biopax_direction` |
| GPML | Entity | `gpml_type` |
| GPML | Reaction | `gpml_line`, `gpml_style`, `modifier:<id>` (arrow type) |
| COBRA JSON | Reaction | `subsystem` |

`sbml_objective_sense` is evaluated by `fba` (see [9](#9-optimization)).

---

## 4. Error Handling

All functions return `pathwaykit::Result<T>` (= `Result<T, pathwaykit::Error>`). `Error`
implements `std::error::Error` (`thiserror`).

| Variant | Meaning |
|---|---|
| `Xml(String)` | Malformed XML, nesting too deep (> 256 levels) |
| `Io(io::Error)` | File/stream error (`?` converts automatically) |
| `Format { format, msg }` | Valid XML, but not a valid KGML/SBML/BioPAX/GPML document |
| `UnknownEntity(id)` | Entity does not exist |
| `UnknownReaction(id)` | Reaction does not exist |
| `UnknownCompartment(id)` | Compartment does not exist |
| `DuplicateId(id)` | ID already exists |
| `Invalid(msg)` | Invalid argument, conflicting modification, parse error (SDF, FASTA) |
| `Json(serde_json::Error)` | JSON error |
| `Solver(msg)` | LP infeasible, unbounded, or solver error |

There are no panics on invalid inputs (verified via fuzzing). Failed modifications leave the
`Pathway` unchanged.

```rust
match pathwaykit::read_file("broken.xml") {
    Ok(p) => println!("{}", p.name),
    Err(pathwaykit::Error::Format { format, msg }) => eprintln!("{format}: {msg}"),
    Err(e) => eprintln!("Error: {e}"),
}
```

---

## 5. Editing

All functions are methods on `Pathway` and validate their arguments beforehand.

### Entities and Compartments

| Method | Description |
|---|---|
| `add_entity(entity)` | Adds an entity. Errors: `DuplicateId`, `UnknownCompartment`. |
| `remove_entity(id, cascade) -> Result<Entity>` | Removes an entity. With `cascade = true`, reactions in which the entity participates as a reactant/product are also removed; otherwise returns an error. Modifier, component, and relation references are always removed. |
| `rename_entity(old, new)` | Changes the ID and updates all references, including inside gene rules. |
| `set_compartment(entity, Option<&str>)` | Sets or clears the compartment. |
| `add_compartment(c)` | Adds a compartment. |

### Reactions

| Method | Description |
|---|---|
| `add_reaction(r)` | All referenced entities must exist. |
| `remove_reaction(id) -> Result<Reaction>` | Removes a reaction. |
| `rename_reaction(old, new)` | Changes the ID. |
| `set_stoichiometry(reaction, entity, coefficient, product)` | Sets or adds the coefficient on the product (`true`) or reactant side; `0` removes the participant. |
| `add_modifier(reaction, entity)` / `remove_modifier(...)` | Manages modifiers. |
| `reverse_reaction(id)` | Swaps reactants and products; flux bounds are mirrored. |
| `set_reversible(id, bool)` | Sets the reversible flag. |
| `set_bounds(id, lower, upper)` | Sets flux bounds (`None` = unset); `lower > upper` returns an error. |
| `set_objective(reaction)` | Sets the reaction as the sole objective function (all others set to 0). |
| `split_reversible(id) -> Result<(String, String)>` | Splits into `<id>_fwd` and `<id>_rev` (irreversible); returns both IDs. |

### Knockouts

| Method | Description |
|---|---|
| `knockout_reaction(id)` | Sets both flux bounds to 0. |
| `knockout_gene(gene) -> Result<Vec<String>>` | Blocks every reaction whose `gene_rule` evaluates to false without this gene; reactions that only list the gene as a modifier (without a rule) are also blocked. Returns the blocked reaction IDs. |

`eval_rule(rule: &str, present: &dyn Fn(&str) -> bool) -> Option<bool>` (in `edit`) evaluates a
gene rule (`and`, `or`, parentheses); returns `None` if the rule is malformed.

### Structure

| Method | Description |
|---|---|
| `remove_orphans() -> Vec<String>` | Removes entities not part of any reaction, relation, or complex. |
| `subpathway(&[&str]) -> Result<Pathway>` | Creates a submodel from the specified reactions along with all referenced entities and compartments. |
| `merge(&other) -> Result<(usize, usize)>` | Merges another model into this one. Matching entity IDs are unified (xrefs merged, missing fields filled in), and reactions with existing IDs are skipped. Atomic. Returns: `(new entities, new reactions)`. |
| `prefix_ids(prefix)` | Prepends a prefix to all IDs (useful before calling `merge`). |

```rust
use pathwaykit::{Entity, EntityKind, Reaction, StoichRef};

fn demo(p: &mut pathwaykit::Pathway, other: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
    p.add_entity(Entity::new("D", "Metabolite D", EntityKind::Compound))?;
    let mut r = Reaction::new("R4", false);
    r.reactants.push(StoichRef::new("C", 1.0));
    r.products.push(StoichRef::new("D", 2.0));
    p.add_reaction(r)?;

    p.set_stoichiometry("R4", "D", 3.0, true)?;
    p.rename_entity("D", "D_new")?;
    p.set_bounds("R4", Some(0.0), Some(50.0))?;

    let blocked = p.knockout_gene("g1")?;
    println!("blocked: {blocked:?}");

    let mut o = other.clone();
    o.prefix_ids("m2_");
    let (ents, reacts) = p.merge(&o)?;
    println!("{ents} entities, {reacts} reactions added");
    p.validate()
}
```

---

## 6. Formats in Detail

### 6.1 KGML

`kgml::{read_str, read_file, write_string, write_file}`

Reading:
* `<entry>` → `Entity`; `id` = entry ID, `name` = KEGG identifiers (`cpd:…`, `hsa:…`, `ec:…`, `ko:…`),
  `type` → `EntityKind` (`compound`, `gene`/`ortholog`/`enzyme`, `group` → `Group` with
  `components`, `map`/`pathway` → `Map`, otherwise `Other`). The original type is preserved in `extra["kgml_type"]`.
* `<graphics>` → `Entity::graphics`.
* KEGG identifiers become `Xref`s (`kegg.compound`, `kegg.genes`, `ec-code`, …).
* `<reaction name="rn:…">` → `Reaction`; type `reversible`/`irreversible` → `reversible`. The
  enzyme (entry with the same `id`) becomes a modifier. Stoichiometry is always 1.
* `<relation>` → `Relation` with `kind` (`PPrel`, `ECrel`, `GErel`, `PCrel`, `maplink`, …) and
  `subtype` entries.

Writing: Entries, graphics, reactions with `substrate`/`product`, relations. Stoichiometry,
flux bounds, and gene rules are lost.

### 6.2 SBML

`sbml::{…}` – Level 2 and 3 are read; Level 3 Version 1 with FBC Version 2 is written.

* `<compartment>` → `Compartment`; `<species>` → `Entity` (compartment, charge, initial amount,
  `boundaryCondition`), `fbc:geneProduct` → `Entity` (kind `Gene`).
* `<reaction>`: reactants/products with stoichiometry, `modifierSpeciesReference` → modifiers,
  `reversible`, `fbc:lowerFluxBound`/`upperFluxBound` (parameter references are resolved),
  `fbc:geneProductAssociation` → `gene_rule`.
* Legacy COBRA convention (`LOWER_BOUND`/`UPPER_BOUND` as parameters in `kineticLaw`) is recognized.
* `fbc:objective` → `Reaction::objective`; optimization direction in `extra["sbml_objective_sense"]`.
* Annotations with `bqbiol:is` / `isVersionOf` (identifiers.org URIs) → `Xref`s; preserved on write.
* When writing, flux bounds are exported as global parameters (parameter IDs do not collide
  with model IDs).

Not evaluated: kinetic laws, rules, events, units, function definitions.
A gene appearing in a gene rule is written as `fbc:geneProduct` and cannot simultaneously be a
modifier.

### 6.3 BioPAX

`biopax::{…}` – Level 3, RDF/XML.

Reading: `SmallMolecule`, `Protein`, `Dna`, `Rna`, `Complex`, `PhysicalEntity` → `Entity`;
`BiochemicalReaction` and other `Conversion` classes → `Reaction` (stoichiometry from
`Stoichiometry` objects); `Catalysis`/`Control` → modifiers; `*Reference` provides formula, mass,
sequence, and xrefs; `CellularLocationVocabulary` → compartments. References via `rdf:resource` and
nested objects are resolved, and relative URIs are properly combined with `xml:base`.
Direction (`LEFT-TO-RIGHT`, `REVERSIBLE`, …) is stored in `extra["biopax_direction"]`.

Writing: an `owl:Ontology` header, entities with reference objects and xrefs, reactions with
stoichiometry and catalysis.

Rejected with `Error::Format`: BioPAX Level 2 (different namespace) and non-RDF/XML. Other
RDF serializations (Turtle, N-Triples) are not supported.

### 6.4 GPML

`gpml::{…}` – reads 2007–2013a, writes 2013a.

GPML is a drawing format. Translation into reactions is therefore an interpretation:

| GPML | Model |
|---|---|
| `DataNode` type `Metabolite` | `Compound` |
| `GeneProduct`, `Protein`, `Rna`, `Complex`, `Pathway` | `Gene`, `Protein`, `Rna`, `Complex`, `Map` |
| `Group` | Entity with `components` |
| Line Metabolite → Metabolite | `Reaction` (reversible if both ends have arrowheads) |
| Line ending at an *anchor* of a reaction line | Additional reactant/product (arrow pointing to anchor) or modifier (catalysis, stimulation, inhibition) |
| Any other line | `Relation` (`kind` = arrowhead, e.g., `mim-catalysis`) |
| `Label` | `Map` entity if referenced by a line |

Database cross-references (`Xref Database`/`ID`) are matched against identifiers.org names
(e.g., "Entrez Gene" ↔ `ncbigene`, "ChEBI" ↔ `chebi`). Coordinates from versions prior to 2010
are divided by 15. Writing produces GPML 2013a with `Interaction` elements.

Not imported: shapes, states, infobox, embedded BioPAX, literature references; coefficients
are written as 1. Written files have been verified by re-parsing, not validated against the XSD
or opened in PathVisio.

### 6.5 COBRA JSON

`cobra_json::{…}` – the format used by COBRApy (`cobra.io.save_json_model`) and BiGG.

`metabolites` → `Entity` (formula, charge, compartment, annotation → xrefs), `genes` → genes,
`reactions` → `Reaction` (stoichiometry from `metabolites`, bounds, `objective_coefficient`,
`gene_reaction_rule`, `subsystem` in `extra`), `compartments` → `Compartment`. Writing produces
the same structure. This format is not XML; `detect_format` recognizes it by its JSON structure.

### 6.6 Information Loss During Conversion

| From → To | Lost information |
|---|---|
| KGML/GPML → SBML/BioPAX/COBRA | Relations, layout; stoichiometry is 1 |
| SBML/COBRA → KGML/GPML | Stoichiometry, flux bounds, gene rules, objective |
| SBML/COBRA → BioPAX | Flux bounds, objective, gene rules |
| BioPAX → others | Details not represented in the model (provenance, evidence, pathway steps) |

Entities and reactions are preserved across all conversions (verified against real-world example
files).

---

## 7. Graph Analysis

`graph::…` – uses `petgraph`.

| Function | Return Type | Description |
|---|---|---|
| `bipartite_graph(&p)` | `DiGraph<graph::Node, graph::Edge>` | Nodes `Node::Entity(id)` / `Node::Reaction(id)`; edges `Substrate`, `Product`, `Modifier`. Reversible reactions receive reverse edges. |
| `species_graph(&p, ignore)` | `(DiGraph<String,String>, HashMap<String, NodeIndex>)` | Edge `a → b` weighted with the reaction ID if a reaction consumes `a` and produces `b`. `ignore` excludes entities (e.g., ATP, H2O). |
| `shortest_path(&p, from, to, ignore)` | `Option<Vec<(String, Option<String>)>>` | Path with the fewest reactions; elements are `(entity, reaction used to reach it)`, with the first having `None`. |
| `connected_components(&p)` | `Vec<Vec<String>>` | Weakly connected components (largest first); isolated entities form their own components. |
| `cycles(&p, ignore)` | `Vec<Vec<String>>` | Strongly connected components with more than one entity in the species graph. |
| `scope(&p, seeds)` | `(BTreeSet<String>, BTreeSet<String>)` | Network expansion: reachable entities and triggered reactions; reversible reactions work in both directions. |
| `dead_ends(&p)` | `(Vec<String>, Vec<String>)` | Metabolites that are only produced or only consumed (excluding boundary species, accounting for reversibility). |

```rust
use pathwaykit::graph;

fn demo(p: &pathwaykit::Pathway) {
    let route = graph::shortest_path(p, "A", "C", &["ATP", "H2O"]);
    let (reachable, fired) = graph::scope(p, &["A"]);
    let (only_produced, only_consumed) = graph::dead_ends(p);
    let g = graph::bipartite_graph(p);
    println!("{route:?} {} {} {} {} {}", reachable.len(), fired.len(),
             only_produced.len(), only_consumed.len(), g.node_count());
}
```

---

## 8. Stoichiometry

`stoich::StoichMatrix` – sparse matrix `S` (rows: metabolites, columns: reactions).

| Member | Description |
|---|---|
| `species: Vec<String>`, `reactions: Vec<String>` | Row and column labels |
| `matrix: sprs::CsMat<f64>` | The matrix (products positive, reactants negative) |
| `StoichMatrix::from_pathway(&p)` | Construction. Rows include only non-`boundary` entities participating in reactions. |
| `shape() -> (usize, usize)` | `(metabolites, reactions)` |
| `to_dense() -> DMatrix<f64>` | Dense `nalgebra` matrix |
| `rank() -> usize` | Numerical rank (SVD) |
| `null_space() -> DMatrix<f64>` | Orthonormal basis of `S v = 0`; columns span `reactions` |
| `conservation_relations() -> DMatrix<f64>` | Basis of the left null space `Sᵀ y = 0`; columns span `species` |
| `net_rates(&flux) -> Vec<f64>` | Net production rate `S v` |

`stoich::null_space(&DMatrix<f64>) -> DMatrix<f64>` computes the null space of an arbitrary matrix
(via eigendecomposition of `AᵀA`). This is intended for small to medium-sized networks; it is too
slow for genome-scale models.

```rust
use pathwaykit::stoich::StoichMatrix;

fn demo(p: &pathwaykit::Pathway) {
    let s = StoichMatrix::from_pathway(p);
    let (m, n) = s.shape();
    println!("{m}×{n}, rank {}, modes {}", s.rank(), s.null_space().ncols());
    println!("Conservation relations: {}", s.conservation_relations().ncols());
}
```

---

## 9. Optimization

`fba::…` – linear programs with `good_lp` (pure Rust backend `microlp`).

### `FbaOptions`

| Field | Default | Meaning |
|---|---|---|
| `default_bound: f64` | `1000.0` | Bound applied to unset flux bounds |
| `maximize: Option<bool>` | `None` | Overrides the objective direction; if `None`, uses `extra["sbml_objective_sense"]`, defaulting to maximization |
| `bound_cap: Option<f64>` | `None` | Clamps all bounds to `[-cap, cap]` (workaround for false "infeasible" results) |

### Functions

| Function | Return Type | Description |
|---|---|---|
| `fba(&p, &opts)` | `FbaResult { objective, fluxes: BTreeMap<String,f64> }` | Optimizes Σ `objective · v` subject to `S v = 0` and flux bounds. |
| `fva(&p, &opts, fraction)` | `BTreeMap<String,(f64,f64)>` | Minimum and maximum flux of each reaction at least at `fraction ×` optimum (`1.0` = strict). Tolerance: `1e-7 · max(1, |opt|)`. |
| `single_reaction_knockouts(&p, &opts)` | `BTreeMap<String, Option<f64>>` | Objective value after knocking out each reaction; `None` = infeasible. |
| `single_gene_knockouts(&p, &opts)` | `BTreeMap<String, Option<f64>>` | Same for each gene (`knockout_gene`). |
| `essential_reactions(&p, &opts, threshold)` | `Vec<String>` | Reactions whose knockout lowers the optimum below `threshold ×` wild-type or makes the model infeasible. |

All functions return `Error::Solver` if the model is infeasible or unbounded; the error message
mentions `bound_cap` as a hint. A model requires at least one reaction with `objective != 0`
(`set_objective`).

```rust
use pathwaykit::fba::{FbaOptions, fba, fva, essential_reactions};

fn demo(p: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
    let opts = FbaOptions { bound_cap: Some(1e5), ..Default::default() };
    let r = fba(p, &opts)?;
    println!("Optimum {}", r.objective);
    let ranges = fva(p, &opts, 0.95)?;
    println!("{:?}", ranges.get("R3"));
    println!("{:?}", essential_reactions(p, &opts, 0.5)?);
    Ok(())
}
```

Validation: FBA/FVA results match scipy/HiGHS on RECON1 and 40 random networks.

---

## 10. Sequences and Chemistry

`seq::…` using `bio` (rust-bio) and `bio_files`.

| Function | Description |
|---|---|
| `seq::formula_from_sdf(&str) -> Result<(String, f64)>` | Molecular formula (Hill notation) and mass (g/mol) from an SDF record. Only explicitly specified atoms are counted. |
| `seq::gc_content(&str) -> f32` | GC fraction 0…1. |
| `Pathway::attach_sdf(entity, sdf_text)` | Stores formula and mass on the entity. |
| `Pathway::attach_fasta(BufRead) -> Result<usize>` | Matches FASTA entries and returns the number of entities assigned a new sequence. |
| `Pathway::write_fasta(Write) -> Result<usize>` | Writes all sequences (header: ID and name); returns the count. |

**Matching rules for `attach_fasta`** – only entities of kinds `Gene`, `Rna`, `Protein`,
`Enzyme`, and `Other` receive sequences, and only if they do not already have one. An entry matches
if its ID equals the entity ID, a space-separated component of its name, or an xref (`id` or
`db:id`). An unprefixed ID (`10`) also matches the local part of a prefixed name (`hsa:10`), whereas
a prefixed ID (`hsa:10`) never matches `mmu:10`.

```rust
use std::io::BufReader;

fn demo(p: &mut pathwaykit::Pathway) -> pathwaykit::Result<()> {
    let n = p.attach_fasta(BufReader::new(std::fs::File::open("genes.fasta")?))?;
    println!("{n} sequences");
    p.attach_sdf("C00031", &std::fs::read_to_string("glucose.sdf")?)?;
    p.write_fasta(std::fs::File::create("out.fasta")?)?;
    Ok(())
}
```

---

## 11. XML Tree

`xml::{Element, Node}` is the internal tree layer built on `quick-xml`, publicly exposed for
implementing custom format modules.

| Member | Description |
|---|---|
| `Element { name, attrs, children }` | Qualified name, attributes, children (`Node::Element` / `Node::Text`) |
| `Element::parse(&str) -> Result<Element>` | Parses a document; iterative, maximum depth 256. |
| `new`, `with_attr`, `with_text`, `with_child`, `set_attr`, `push` | Construction |
| `attr(key)` | Attribute lookup by full name, then by local name (`rdf:ID` ≙ `ID`) |
| `child(local)`, `children_named(local)`, `elements()`, `descendants()` | Navigation by local name |
| `local_name()`, `text()` | Local name, concatenated text |
| `to_xml_string()`, `to_document()` | Output without/with XML declaration (indented) |

---

## 12. Recipes

**Convert a KEGG pathway to SBML and verify roundtrip**

```rust
use pathwaykit::{Format, read_file, read_str, write_string};
fn main() -> pathwaykit::Result<()> {
    let p = read_file("ec00980.xml")?;
    let back = read_str(&write_string(&p, Format::Sbml)?)?;
    assert_eq!(p.entities.len(), back.entities.len());
    assert_eq!(p.reactions.len(), back.reactions.len());
    Ok(())
}
```

**Analyze a genome-scale model (RECON1, BiGG JSON, or SBML)**

```rust
use pathwaykit::{fba::{FbaOptions, fba}, read_file};
fn main() -> pathwaykit::Result<()> {
    let p = read_file("RECON1.xml")?;
    let opts = FbaOptions { bound_cap: Some(1e5), ..Default::default() };
    println!("{}", fba(&p, &opts)?.objective);
    Ok(())
}
```

**Modify medium and compare growth**

```rust
use pathwaykit::{fba::{FbaOptions, fba}, Pathway};
fn demo(p: &Pathway) -> pathwaykit::Result<()> {
    let mut q = p.clone();
    q.set_bounds("EX_glc_e", Some(0.0), None)?;      // remove glucose
    let (a, b) = (fba(p, &FbaOptions::default())?, fba(&q, &FbaOptions::default())?);
    println!("{} -> {}", a.objective, b.objective);
    Ok(())
}
```

**Merge two models**

```rust
fn demo(a: &mut pathwaykit::Pathway, b: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
    let mut b = b.clone();
    b.prefix_ids("b_");           // avoids accidental merging of identical IDs
    a.merge(&b)?;
    a.validate()
}
```

**Command-line tools** (examples): `cargo run --release --example check file.xml` reads and
validates a file and writes it into all formats; `recon` and `recon_fba` load RECON1; `fuzz` tests
robustness; `xcheck` exports data for cross-checking with scipy.

---

## 13. Limitations and FAQ

**Why am I missing relations after conversion?** SBML, BioPAX, and COBRA JSON do not support
KGML relations. They remain in the `Pathway` struct, but are not written out.

**Why is stoichiometry from KGML always 1?** KGML does not contain stoichiometric coefficients.
Set them with `set_stoichiometry` if you know them.

**FBA reports "infeasible" even though the model is solvable.** With very large bounds
(±999999), the simplex solver `microlp` can falsely fail. Set `FbaOptions::bound_cap`
(e.g., `Some(1e5)`).

**How large can models be?** Reading and writing RECON1 (3,741 reactions) takes under one second,
and FBA takes about one second. FVA and knockout scans solve one LP per reaction or gene and
take proportionally longer on genome-scale models. Null space and conservation relations are dense
computations intended for small to medium-sized networks.

**Can I read Turtle/N-Triples (BioPAX)?** No, only RDF/XML. Level 2 is rejected.

**Is GPML output PathVisio-compatible?** Output follows GPML 2013a and re-parses cleanly, but
has not been validated against the XSD or tested in PathVisio.

**Thread safety.** All types are plain data structures without global state; `&Pathway` can be
read concurrently across multiple threads.

**License.** MIT License
