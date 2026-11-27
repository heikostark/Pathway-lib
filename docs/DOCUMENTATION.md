# pathwaykit – Documentation

Complete reference of all public types and functions. For an overview, see the
[README](../README.md). All examples are runnable with `use pathwaykit::…`; the complete
example is located in `examples/quickstart.rs`.

## Contents

1. [Concepts](#1-concepts)
2. [Input and Output (`lib.rs`)](#2-input-and-output)
3. [The Model (`model`)](#3-the-model)
4. [Error Handling (`error`)](#4-error-handling)
5. [Editing (`edit`)](#5-editing)
6. [Formats in Detail](#6-formats-in-detail) (KGML, SBML, BioPAX, GPML, COBRA JSON, MAT)
7. [Graph Analysis (`graph`)](#7-graph-analysis)
8. [Stoichiometry (`stoich`)](#8-stoichiometry)
9. [Optimization (`fba`)](#9-optimization)
10. [Sequences and Chemistry (`seq`)](#10-sequences-and-chemistry)
11. [XML Tree (`xml`)](#11-xml-tree)
12. [Recipes](#12-recipes)
13. [Limitations and FAQ](#13-limitations-and-faq)

---

## 1. Concepts

**One model for all formats.** Every file is read into a `Pathway` and can be written from there into
any format. The model is deliberately a union set: KGML and GPML provide layout and relations, SBML and COBRA JSON provide stoichiometry, flux bounds, and gene rules, and BioPAX provides xrefs, sequences, and catalysis.

**IDs.** Entities, reactions, and compartments share a common ID space; an ID may only occur once (`Error::DuplicateId`). The functions in `edit` keep all references consistent.

**Metabolite, Gene, Enzyme.** Genes and enzymes are entities (`EntityKind::Gene`, `Enzyme`, …). In reactions, they appear as *modifiers* (`Reaction::modifiers`) or—when using gene rules—via the `gene_rule` text.

**Flux bounds.** `lower_bound`/`upper_bound` are `Option<f64>`. `None` means "not set"; `Reaction::bounds(default_bound)` resolves this (reversible: `-default…+default`, otherwise `0…default`).

---

## 2. Input and Output

Free functions at the crate root.

| Function | Description |
|---|---|
| `detect_format(xml: &str) -> Result<Format>` | Detects the format from the **document header** (DOCTYPE, namespaces, root attributes), not just the root name; see [Format detection](#format-detection). Also recognizes JSON (COBRA), Metatool, GraphML and GML. |
| `detect_format_info(xml: &str) -> Result<FormatInfo>` | Like `detect_format`, additionally returns the header `version` (`0.7.1`, `2013a`, `L3V1`, `level3`), the `evidence` the decision was based on, `warnings` about unsupported versions and `compressed`. |
| `detect_format_bytes(bytes: &[u8]) -> Result<Format>` | Like `detect_format` for raw bytes: also recognizes **gzip** (decompressed first) and **MAT files** (`MATLAB` magic). |
| `detect_format_info_bytes(bytes: &[u8]) -> Result<FormatInfo>` | `detect_format_info` for raw bytes; `compressed` is `true` for gzip input. |
| `read_str(xml: &str) -> Result<Pathway>` | Reads text; the format is detected automatically. |
| `read_bytes(bytes: &[u8]) -> Result<Pathway>` | Reads bytes: text formats like `read_str`, plus **gzip** (magic `1f 8b`, at most 1 GiB uncompressed, non-nested) and **MATLAB MAT files** (magic `MATLAB`). A UTF-8 BOM is ignored. |
| `read_file(path) -> Result<Pathway>` | Like `read_bytes`, but reads a file; `.gz` and `.mat` work without any extra effort. |
| `write_string(p: &Pathway, format: Format) -> Result<String>` | Serializes into the desired format. |
| `write_file(p, path, format) -> Result<()>` | Writes directly to a file. |
| `convert(xml: &str, to: Format) -> Result<String>` | Shorthand: read, then write to `to`. |

`Format` has the values `Kgml`, `Sbml`, `BioPax`, `CobraJson`, `Gpml`, `Mat`, `GraphMl`, `Gml`, and `Unknown`.
`Mat` is read-only, while `GraphMl` and `Gml` are write-only; attempting the opposite direction or `Unknown` returns an error. `detect_format` also recognizes GraphML and GML, whereas `read_str` rejects them.

### Format detection

`detect_format` looks at the XML prolog and the root start tag; the name of the root element alone is **not** enough
(`pathway` and `Pathway` also occur in unrelated XML files).

| Format | Primary evidence | Fallback without header |
|---|---|---|
| KGML | `<!DOCTYPE pathway SYSTEM "http://www.genome.jp/kegg/xml/KGML_v0.7.1_.dtd">` (the DTD URL contains `kegg/xml/KGML`) | root `pathway` **without** namespace, with `name` and `org` or `number` or an `entry`/`relation`/`reaction` element in the first 64 KiB (hand-written KGML) |
| GPML | root `Pathway` with `xmlns="http://genmapp.org/GPML/…"` (2007, 2008a, …) or `http://pathvisio.org/GPML/…` (2013a) | root `Pathway` **without** any default namespace, with a `Name` attribute and a GPML child element (`Graphics`, `DataNode`, `Interaction`, `Label`, `Shape`, `Group`, `InfoBox`) within the first 64 KiB (evidence `root structure`, with a warning); other `Pathway` roots are `Unknown` |
| SBML | root `sbml` with namespace `http://www.sbml.org/sbml/level…` | root `sbml` if the document declares no namespace at all (a foreign namespace gives `Unknown`) |
| BioPAX | root `RDF` with a namespace `http://www.biopax.org/release/biopax-level…` | none: plain RDF is `Unknown` |
| GraphML | root `graphml` | – |
| COBRA JSON | text starts with `{` | – |
| Metatool / GML | Metatool: lines starting with `-CAT` and one of `-ENZREV`, `-ENZIRREV`, `-METINT` (case-insensitive, no copy of the text); GML: `graph [` / `Creator` | – |

Matching is case-insensitive; the XML declaration, comments, a UTF-8 BOM and a DOCTYPE with an internal subset are
skipped correctly. `FormatInfo::version` is taken from the header (`KGML_v0.7.1_` → `0.7.1`, namespace `…/GPML/2013a` →
`2013a`, SBML `level`/`version` → `L3V1`). `kgml::write_string` writes the DOCTYPE (`kgml::DOCTYPE`), so written KGML is
recognized by its header. The format modules themselves (`kgml::read_str`, `gpml::read_str`) remain lenient and only
check the root name, so a file can still be read explicitly with the matching module.

**Versions and warnings.** `FormatInfo::warnings` is filled for versions the readers do not fully support: SBML Level 1 and BioPAX Level 1/2 (`read_str` then fails with a clear error), GPML newer than 2013a (read, but later elements are ignored) and namespace-less GPML (2013a coordinates are assumed). If a document is `Unknown`, the error of `read_str` names the reason (`evidence`), e.g. *root `<Pathway>` without GPML namespace*.

```rust
use pathwaykit::{Format, detect_format_info};
let info = detect_format_info(&std::fs::read_to_string("hsa00010.xml")?)?;
assert_eq!(info.format, Format::Kgml);
assert_eq!(info.version.as_deref(), Some("0.7.1"));   // evidence: "DOCTYPE"
```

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
The model itself can be saved as JSON using `Pathway::to_json` / `Pathway::from_json` (not to be confused with the COBRA JSON format).

---

## 3. The Model

### `Pathway`

| Field | Type | Meaning |
|---|---|---|
| `id`, `name` | `String` | Identifiers |
| `title` | `Option<String>` | Display name |
| `organism` | `Option<String>` | e.g., KEGG abbreviation `hsa` |
| `source` | `Format` | Source format |
| `meta` | `Metadata` | Description, version, dates, authors, license, links (see 3.2) |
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
| `entity(id)`, `entity_mut(id)` | Lookup; `Option<&Entity>` or `Option<&mut Entity>` |
| `reaction(id)`, `reaction_mut(id)` | Same for reactions |
| `compartment(id)` | Lookup for compartment |
| `validate() -> Result<()>` | Checks for duplicate IDs and validates all references (reaction participants, modifiers, compartments, components, relations) |
| `to_json() -> Result<String>` / `from_json(&str)` | Model ↔ JSON |

Direct modifications to public fields are possible, though they bypass the checks in
[`edit`](#5-editing); call `validate()` afterward.

### 3.2 `Metadata` and `Comment`

`Pathway::meta` holds the descriptive metadata of the file. All fields are public, populated upon loading, output upon writing, and preserved across `clone`, `subpathway`, and JSON. Together with `name`, `title`, and `organism` of `Pathway`, this forms the complete header of a file. Dates remain **unchanged as text** because the formats use different notations.

| Field | Type | KGML | SBML | BioPAX | GPML | COBRA JSON |
|---|---|---|---|---|---|---|
| `description` | `Option<String>` | – | `<notes>` | – (see `comments`) | `Comment` with Source `WikiPathways-description` | `notes.description` or `notes` as text |
| `version` | `Option<String>` | – | – | – | `Version` | `version` |
| `created` | `Option<String>` | Comment `Creation date:` in file header | `dcterms:created` | – | – | – |
| `last_modified` | `Option<String>` | – | `dcterms:modified` | – | `Last-Modified` | – |
| `authors` | `Vec<String>` | – | `dc:creator` (vCard) | – | `Author` (comma-separated) | – |
| `maintainer`, `email` | `Option<String>` | – | `vCard:EMAIL` of the first author (`email`) | – | `Maintainer`, `Email` | – |
| `license` | `Option<String>` | – | – | `availability` | `License` | – |
| `data_source` | `Option<String>` | – | – | `dataSource` (Provenance) | `Data-Source` | – |
| `link`, `image` | `Option<String>` | `link`, `image` | – | – | – | – |
| `xrefs` | `Vec<Xref>` | – | Model annotation (`bqbiol:is`, `hasTaxon`) | `xref` of the pathway and organism xrefs | – | `annotation` |
| `comments` | `Vec<Comment>` | – | – | `comment` (empty source) | remaining `Comment` elements | remaining keys of `notes` |

`Comment { source: String, text: String }` – `source` is the origin of the comment (GPML `Source`, COBRA `notes` key), empty if the format does not track one. Comments with an empty `source` are not written to COBRA JSON.

When writing to SBML, dates are converted into W3CDTF (`5/16/2012` → `2012-05-16`, `Mar 25, 2011 17:54:42 +0900` → `2011-03-25T17:54:42+09:00`); unrecognized formats are omitted there. The `Creation date:` entry from KGML is output again as a comment when writing KGML.

```rust
let p = pathwaykit::read_file("WP543.gpml")?;
println!("{} ({:?})", p.name, p.organism);
println!("{:?} {:?}", p.meta.last_modified, p.meta.license);
println!("{:?}", p.meta.description);
```

Running `cargo run --release --example meta <file>` prints the header of any file.

### `Entity`

| Field | Type | Meaning |
|---|---|---|
| `id`, `name` | `String` | ID and name (in KGML: KEGG identifiers like `cpd:C00031`, space-separated) |
| `display_name` | `Option<String>` | Human-readable name, e.g., set by [`resolve_kegg_names`](#resolving-kegg-names); `label()` returns `display_name`, else `name`, else `id` |
| `synonyms` | `Vec<String>` | Additional names |
| `kind` | `EntityKind` | Type |
| `compartment` | `Option<String>` | Compartment ID |
| `initial_amount` | `Option<f64>` | Initial amount/concentration (SBML) |
| `charge` | `Option<i32>` | Charge |
| `boundary` | `bool` | Boundary condition (ignored in mass balances) |
| `xrefs` | `Vec<Xref>` | Database cross-references |
| `graphics` | `Option<Graphics>` | Layout |
| `components` | `Vec<String>` | Members of complexes/groups |
| `formula` | `Option<String>` | Molecular formula |
| `mass` | `Option<f64>` | Mass |
| `sequence` | `Option<String>` | Sequence (DNA/RNA/Protein) |
| `extra` | `BTreeMap<String, String>` | Additional values |

Constructor: `Entity::new(id, name, kind)`.

`EntityKind`: `Compound` (default), `Gene`, `Rna`, `Protein`, `Enzyme`, `Complex`, `Group`, `Map`, `Other`.

### `Reaction` and `StoichRef`

| Field | Type | Meaning |
|---|---|---|
| `id`, `name` | `String` | (in KGML, the KEGG identifier `rn:R00710`) |
| `display_name`, `synonyms` | `Option<String>`, `Vec<String>` | Human-readable name and additional names; `label()` works like on `Entity` |
| `reversible` | `bool` | |
| `reactants`, `products` | `Vec<StoichRef>` | Participants with `entity: String` and `stoichiometry: f64` |
| `modifiers` | `Vec<String>` | Entities without mass turnover (enzymes, genes) |
| `lower_bound`, `upper_bound` | `Option<f64>` | Flux bounds |
| `objective` | `f64` | Objective function coefficient (0 = not involved) |
| `gene_rule` | `Option<String>` | Boolean rule, e.g., `(g1 and g2) or g3` |
| `xrefs` | `Vec<Xref>` | |
| `extra` | `BTreeMap<String, String>` | |

Constructors and methods: `Reaction::new(id, reversible)`, `StoichRef::new(entity, coefficient)`, `Reaction::bounds(default_bound) -> (f64, f64)`.

### `Relation`

`from`, `to` (entity IDs), `kind: String` (e.g., `PPrel`, `ECrel`, `mim-catalysis`), and `subtypes: Vec<(String, String)>` (name/value, e.g., `("activation", "-->")`).

### `Compartment`, `Xref`, `Graphics`

* `Compartment { id, name, size: Option<f64> }`
* `Xref { db, id }` with `Xref::new(db, id)`; `db` follows identifiers.org conventions whenever possible (`kegg.compound`, `chebi`, `ncbigene`, `uniprot` …).
* `Graphics { label, x, y, width, height, shape, fg_color, bg_color }` (pixel coordinates)

### 3.7 Keys in `extra`

These values are read, restored when writing back to the same format, and ignored during conversion if the target format does not support them.

| Format | Object | Key |
|---|---|---|
| KGML | Pathway | `kgml_number` |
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

All functions return `pathwaykit::Result<T>` (= `Result<T, pathwaykit::Error>`). `Error` implements `std::error::Error` (`thiserror`).

| Variant | Meaning |
|---|---|
| `Xml(String)` | Malformed XML, nesting too deep (> 256 levels) |
| `Io(io::Error)` | File/stream error (`?` converts automatically) |
| `Format { format, msg }` | Valid XML, but not a valid KGML/SBML/BioPAX/GPML document |
| `UnknownEntity(id)` | Entity does not exist |
| `UnknownReaction(id)` | Reaction does not exist |
| `UnknownCompartment(id)` | Compartment does not exist |
| `DuplicateId(id)` | ID already assigned |
| `Invalid(msg)` | Invalid argument, conflicting modification, parse error (SDF, FASTA) |
| `Json(serde_json::Error)` | JSON error |
| `Solver(msg)` | LP infeasible, unbounded, or solver error |

There are no panics on invalid inputs (verified via fuzzing). Failed modifications leave the `Pathway` unchanged.

```rust
match pathwaykit::read_file("broken.xml") {
    Ok(p) => println!("{}", p.name),
    Err(pathwaykit::Error::Format { format, msg }) => eprintln!("{format}: {msg}"),
    Err(e) => eprintln!("Error: {e}"),
}
```

---

## 5. Editing

All functions are methods on `Pathway` and validate their arguments upfront.

### Entities and Compartments

| Method | Description |
|---|---|
| `add_entity(entity)` | Adds an entity. Errors: `DuplicateId`, `UnknownCompartment`. |
| `remove_entity(id, cascade) -> Result<Entity>` | Removes an entity. With `cascade = true`, reactions in which the entity participates as a reactant/product are removed; otherwise returns an error. Modifier, component, and relation references are always deleted. |
| `rename_entity(old, new)` | Changes the ID and updates all references, including in gene rules. |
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
| `set_reversible(id, bool)` | Sets the flag. |
| `set_bounds(id, lower, upper)` | Sets flux bounds (`None` = not set); `lower > upper` returns an error. |
| `set_objective(reaction)` | Makes the reaction the sole objective function (sets all others to 0). |
| `split_reversible(id) -> Result<(String, String)>` | Splits into `<id>_fwd` and `<id>_rev` (irreversible); returns both IDs. |

### Knockouts

| Method | Description |
|---|---|
| `knockout_reaction(id)` | Sets both flux bounds to 0. |
| `knockout_gene(gene) -> Result<Vec<String>>` | Blocks every reaction whose `gene_rule` evaluates to false without this gene; reactions that only list the gene as a modifier (without a rule) are also blocked. Returns the blocked reaction IDs. |

`eval_rule(rule: &str, present: &dyn Fn(&str) -> bool) -> Option<bool>` (in `edit`) evaluates a gene rule (`and`, `or`, parentheses); returns `None` for a malformed rule.

### Resolving KEGG Names

KGML only stores identifiers (`cpd:C00033`, `rn:R00710`, `ec:1.2.1.3`). Using the KEGG flatfiles (`compound`, `glycan`, `reaction`, `enzyme`, also `drug`; format `ENTRY … /// `, plain or `.gz`), names and details can be loaded.

**`KeggDb`** (`pathwaykit::keggdb`, exported at crate root):

| Method | Description |
|---|---|
| `KeggDb::new()` | Empty database |
| `parse(&str) -> Result<usize>` | Parses flatfile text, returns the number of entries; tolerant of CRLF, missing trailing `///`, and unknown fields |
| `load_file(path) -> Result<usize>` | Loads a file (gzip is detected); multiple calls accumulate |
| `KeggDb::from_files(&[path])` | Loads multiple files at once |
| `get(id) -> Option<&KeggEntry>` | `C00033`, `cpd:C00033`, `G00143`, `R00710`, `rn:R00710`, `1.2.1.3`, `ec:1.2.1.3`, `EC 1.2.1.3` |
| `len()`, `is_empty()`, `count(&KeggKind)`, `entries()` | Overview |

**`KeggEntry`**: `id`, `kind` (`KeggKind::{Compound, Glycan, Drug, Reaction, Enzyme, Other}`), `names` (all names from `NAME`, the first being the primary name), `fields` (all fields line by line). Helper methods: `name()` (primary name; reactions without a name: `DEFINITION`, glycans without a name: `COMPOSITION`), `formula()`, `exact_mass()`, `mol_weight()` (glycans: `MASS`), `equation()`, `enzymes()`, `dblinks() -> Vec<(db, ids)>`, `field(key)`, `text(key)`.

**`Pathway::resolve_kegg_names(&db, &ResolveOptions) -> ResolveReport`** looks up the identifiers of each entity and reaction (tokens `cpd:`, `gl:`, `dr:`, `rn:`, `ec:` in `name`, unprefixed `C…`/`G…`/`D…`/`R…`/EC numbers, as well as the xrefs `kegg.compound`, `kegg.glycan`, `kegg.drug`, `kegg.reaction`, `ec-code` – thus it also works for BiGG/COBRA models) and populates:

* `display_name` and `synonyms` (primary name and additional names; if multiple identifiers are present, the first matched one provides the primary name, and the others become synonyms);
* with `add_details`: `formula`, `mass` (molecular weight), `extra["kegg_exact_mass"]`, for enzymes `extra["sysname"]`/`["class"]`, for glycans `extra["composition"]`, xrefs from `DBLINKS` (CAS, ChEBI as `CHEBI:…`, PubChem, KNApSAcK, …), for reactions EC numbers (`ec-code`), `extra["equation"]` (with identifiers), and `extra["definition"]` (with names);
* with `apply_stoichiometry`: coefficients from `EQUATION` (KGML lacks these). Only numeric values are adopted (`2 C00009`, `0.5 C00010`); `n` and `(n+1)` remain at 1. Applies only to reactions with a single reaction identifier; the drawing direction in KGML may be opposite to the equation;
* with `labels_from_graphics`: for genes, orthologs, and maps without a database entry, uses the name from the map (first gene symbol `ALDOA, ALDA, …` → `ALDOA`, maps: title without `TITLE:`). Pure identifiers (`K01905`, `C00033`) are not adopted as names.

`name` and all identifiers remain unchanged; therefore, writing back to KGML afterwards produces an identical file. Already populated values are only replaced when `overwrite: true`; a second pass changes nothing. The writers for SBML, BioPAX (also adding `bp:name` for synonyms), GPML, COBRA JSON, GraphML, and GML use `label()`.

**`ResolveReport`**: `entities`/`reactions` (matched), `unresolved_entities`/`unresolved_reactions` (IDs with a KEGG identifier not found in the database), `labeled_from_graphics`, `stoichiometry_updated`.

```rust
use pathwaykit::{KeggDb, ResolveOptions, read_file};

fn main() -> pathwaykit::Result<()> {
    let db = KeggDb::from_files(&["compound", "glycan", "reaction", "enzyme"])?;
    let mut p = read_file("hsa00010.xml")?;
    let report = p.resolve_kegg_names(&db, &ResolveOptions::default());
    println!("{} entities, {} reactions resolved; not found: {:?}", report.entities, report.reactions, report.unresolved_entities);
    println!("{}", p.entity("40").unwrap().label());          // Acetate
    Ok(())
}
```

Note: The KEGG files must contain the required entries. Excerpts (such as example files containing only a subset of entries) will only resolve those; the rest are listed in the report. KO identifiers (`ko:K…`) and genes (`hsa:…`) require separate databases and are not resolved (genes receive the symbol from the map as a fallback).

### Structure

| Method | Description |
|---|---|
| `remove_orphans() -> Vec<String>` | Removes entities not part of any reaction, relation, or complex. |
| `subpathway(&[&str]) -> Result<Pathway>` | Submodel consisting of the specified reactions along with all referenced entities and compartments. |
| `merge(&other) -> Result<(usize, usize)>` | Merges another model in. Matching entity IDs are unified (xrefs merged, missing fields filled in), while reactions with an existing ID are skipped. Atomic. Returns: (new entities, new reactions). |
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
* `<pathway>` attributes: `name`, `title`, `org` → `organism`, `link`/`image` → `meta.link`/`meta.image`; the `Creation date:` comment → `meta.created`.
* `<graphics>` → `Entity::graphics`.
* KEGG identifiers become `Xref`s (`kegg.compound`, `kegg.genes`, `ec-code`, …).
* `<reaction name="rn:…">` → `Reaction`; type `reversible`/`irreversible` → `reversible`. The enzyme (entry with matching `id`) becomes a modifier. Stoichiometry is always 1.
* `<relation>` → `Relation` with `kind` (`PPrel`, `ECrel`, `GErel`, `PCrel`, `maplink`, …) and `subtype` entries.

Writing: entries, graphics, reactions with `substrate`/`product`, relations. Stoichiometry, flux bounds, and gene rules are lost.

### 6.2 SBML

`sbml::{…}` – Level 2 and 3 are read; Level 3 Version 1 with FBC Version 2 is written.

* `<compartment>` → `Compartment`; `<species>` → `Entity` (compartment, charge, initial amount, `boundaryCondition`), `fbc:geneProduct` → `Entity` (kind `Gene`).
* `<reaction>`: reactants/products with stoichiometry, `modifierSpeciesReference` → modifiers, `reversible`, `fbc:lowerFluxBound`/`upperFluxBound` (parameter references are resolved), `fbc:geneProductAssociation` → `gene_rule`.
* Legacy COBRA convention (`LOWER_BOUND`/`UPPER_BOUND` as parameters in `kineticLaw`) is recognized.
* `fbc:objective` → `Reaction::objective`; objective sense in `extra["sbml_objective_sense"]`.
* Annotations with `bqbiol:is` / `isVersionOf` (identifiers.org URIs) → `Xref`s; preserved on write.
* When writing, flux bounds are output as global parameters (parameter IDs do not collide with model IDs).

IDs are kept unchanged, including SBML prefixes `M_`, `R_`, `G_` (COBRApy strips them, whereas here they are preserved so writing remains lossless). To compare against COBRA JSON or MAT, simply strip the prefixes (`examples/compare.rs`).

Not evaluated: kinetic laws, rules, events, units, function definitions.
A gene appearing in a gene rule is written as `fbc:geneProduct` and cannot simultaneously be a modifier.

### 6.3 BioPAX

`biopax::{…}` – Level 3, RDF/XML.

Reading: `SmallMolecule`, `Protein`, `Dna`, `Rna`, `Complex`, `PhysicalEntity` → `Entity`;
`BiochemicalReaction` and other `Conversion` classes → `Reaction` (stoichiometry from `Stoichiometry` objects); `Catalysis`/`Control` → modifiers; `*Reference` provides formula, mass, sequence, and xrefs; `CellularLocationVocabulary` → compartments. References via `rdf:resource` and nested objects are resolved, and relative URIs are properly combined with `xml:base`.
Direction (`LEFT-TO-RIGHT`, `REVERSIBLE`, …) is stored in `extra["biopax_direction"]`.

Writing: an `owl:Ontology` header, entities with reference objects and xrefs, reactions with stoichiometry and catalysis.

Rejected with `Error::Format`: BioPAX Level 2 (different namespace) and non-RDF/XML. Other RDF serializations (Turtle, N-Triples) are not supported.

### 6.4 GPML

`gpml::{…}` – reads 2007–2013a, writes 2013a.

GPML is a drawing. Translating it into reactions is therefore an interpretation:

| GPML | Model |
|---|---|
| `DataNode` type `Metabolite` | `Compound` |
| `GeneProduct`, `Protein`, `Rna`, `Complex`, `Pathway` | `Gene`, `Protein`, `Rna`, `Complex`, `Map` |
| `Group` | Entity with `components` |
| Line Metabolite → Metabolite | `Reaction` (reversible if both ends have arrowheads) |
| Line ending at an *anchor* of a reaction line | additional reactant/product (arrow pointing to anchor) or modifier (catalysis, stimulation, inhibition) |
| Any other line | `Relation` (`kind` = arrowhead, e.g., `mim-catalysis`) |
| `Label` | `Map` entity if a line points to it |

Database cross-references (`Xref Database`/`ID`) are matched against identifiers.org names (e.g., "Entrez Gene" ↔ `ncbigene`, "ChEBI" ↔ `chebi`). Coordinates from versions prior to 2010 are divided by 15. Writing produces GPML 2013a with `Interaction` elements.

Not imported: shapes, states, infobox, embedded BioPAX, literature references; coefficients are written as 1. The generated file was verified by re-reading it, not validated against the XSD or opened in PathVisio.

### 6.5 COBRA JSON

`cobra_json::{…}` – the format used by COBRApy (`cobra.io.save_json_model`) and BiGG.

`metabolites` → `Entity` (formula, charge, compartment, annotation → xrefs), `genes` → genes, `reactions` → `Reaction` (stoichiometry from `metabolites`, bounds, `objective_coefficient`, `gene_reaction_rule`, `subsystem` in `extra`), `compartments` → `Compartment`. Writing generates the same structure. This format is not XML; `detect_format` identifies it from the JSON structure.

### 6.6 MATLAB MAT (COBRA Toolbox)

`mat::{read_bytes, read_file}` – read-only. MATLAB Level 5 files (`save -v5`/`-v7`), little and big endian, including zlib-compressed elements (`miCOMPRESSED`). MAT v7.3 (HDF5) is rejected with an error message.
Reads the first struct variable containing the fields `rxns` and `S`:

| MAT Field | Model |
|---|---|
| `mets`, `metNames`, `metFormulas`, `metCharge`/`metCharges` | Metabolites (name, formula, charge) |
| Compartment | from `comps`/`compNames`, else inferred from the ID suffix (`_c`, `[c]`); known abbreviations receive names (`c` → cytosol, `e` → extracellular space, …) |
| `metKEGGID`, `metChEBIID`, `metHMDBID`, `metPubChemID`, `metBiGGID` | `Xref`s (multiple values separated by `;`) |
| `genes` | Gene entities (IDs only; MAT files do not contain gene names) |
| `rxns`, `rxnNames`, `subSystems` | Reactions, name, `extra["subsystem"]` |
| `S` (dense or sparse) | Stoichiometry (negative = reactant, positive = product) |
| `lb`, `ub`, `c`, `rev` | Flux bounds, objective function, reversibility (`lb < 0`, else `rev`) |
| `grRules` | `gene_rule` |
| `rxnECNumbers`, `rxnKEGGID` | Reaction xrefs |
| `modelID`/`description`/`modelName`, `osenseStr`/`osense` | `id`/`name`, objective sense (`extra["sbml_objective_sense"]`) |

Not read: `b`, `csense`, `rules`, complex numbers, objects. The dimensions of `S`, `mets`, and `rxns` must match, otherwise `Error::Format` is returned. There is no writer for this format.

### 6.7 GraphML and GML (Graph Export)

`graphml::{write_string, write_string_with, write_file, write_file_with}` and the same in `gml::`; write-only.
Both formats describe the exact same directed graph generated from the model by `export::build`.
`write_string(&p, Format::GraphMl)` / `Format::Gml` use the default options.

**`GraphOptions`** (crate root):

| Field | Default | Meaning |
|---|---|---|
| `kind: GraphKind` | `Bipartite` | `Bipartite`: entity and reaction nodes, edges substrate → reaction → product and modifier → reaction (lossless). `Species`: entity nodes only, one edge per substrate/product pair of a reaction. |
| `ignore: Vec<String>` | empty | Entities to omit along with their edges (e.g., `atp_c`, `h2o_c`). |
| `relations: bool` | `true` | Output `Pathway::relations` as edges of type `relation`. |

**Node attributes:** `name`, `type` (`compound`, `gene`, `protein`, …, `reaction`), `compartment`, `formula`, `charge`, `mass`, `initialAmount`, `boundary`, `xrefs` (`db:id;db:id`), layout `x`, `y`, `width`, `height`, `shape`, `fgColor`, `bgColor`; for reactions additionally `reversible`, `lowerBound`, `upperBound`, `objective`, `geneRule`, `subsystem`.
**Edge attributes:** `type` (`substrate`, `product`, `modifier`, `reaction`, `relation`), `stoichiometry`, `reaction`; in the species graph `name` and `reversible`; for relations `kind` and `subtypes` (`name=value;…`).
**Graph attributes:** `id`, `name`, `title`, `organism`, `source`, `graphType`, as well as metadata (`description`, `version`, `created`, `lastModified`, `license`, `dataSource`, `link`, `authors`). Empty values are omitted. Reversible reactions do not produce reverse edges, instead carrying the `reversible` attribute.

*GraphML:* Node ID = ID of the entity or reaction. A `<key>` with its type (`string`, `double`, `long`, `boolean`) is declared for each attribute used.
*GML:* GML requires integer node IDs; they are assigned sequentially, while the model ID is stored in `label` (which NetworkX uses to name nodes). The display name is stored in `name`. Strings are 7-bit clean (`&quot;`, `&amp;`, `&#NNN;`), booleans are `0`/`1`, floats always include a decimal point, and coordinates are placed inside a `graphics [ x y w h ]` block. Parallel edges (multiple reactions between two species) are marked with `multigraph 1`.

When read with NetworkX (`read_graphml`, `read_gml`), both formats produce identical nodes, edges, and attributes, even with special characters. Cytoscape, Gephi, and yEd have not been tested.

```rust
use pathwaykit::{GraphKind, GraphOptions, gml, graphml};

fn demo(p: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
    graphml::write_file(p, "net.graphml")?;
    let opts = GraphOptions { kind: GraphKind::Species, ignore: vec!["atp_c".into()], ..Default::default() };
    gml::write_file_with(p, "species.gml", &opts)
}
```

### 6.8 Loss During Conversion

| From → To | What is lost |
|---|---|
| KGML/GPML → SBML/BioPAX/COBRA | Relations, layout; stoichiometry defaults to 1 |
| any → GraphML/GML | Model format details such as gene-name mappings, sequences, complex components; the output is a graph, not a model file (cannot be read back) |
| MAT → SBML/COBRA JSON | Gene names are absent from the start; flux bounds, objective, and gene rules are preserved |
| SBML/COBRA → KGML/GPML | Stoichiometry, flux bounds, gene rules, objective |
| SBML/COBRA → BioPAX | Flux bounds, objective, gene rules |
| BioPAX → others | Details not represented in the common model (provenance, evidence, pathway steps) |

Entities and reactions are preserved across all conversions (verified on real-world sample files).

---

## 7. Graph Analysis

`graph::…` – uses `petgraph`.

| Function | Return Type | Description |
|---|---|---|
| `bipartite_graph(&p)` | `DiGraph<graph::Node, graph::Edge>` | Nodes `Node::Entity(id)` / `Node::Reaction(id)`; edges `Substrate`, `Product`, `Modifier`. Reversible reactions get reverse edges. |
| `species_graph(&p, ignore)` | `(DiGraph<String,String>, HashMap<String, NodeIndex>)` | Edge `a → b` with the reaction ID as weight if a reaction consumes `a` and produces `b`. `ignore` hides entities (e.g., ATP, H2O). |
| `shortest_path(&p, from, to, ignore)` | `Option<Vec<(String, Option<String>)>>` | Path with the fewest reactions; elements are (entity, reaction via which it was reached), with `None` for the first element. |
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
| `StoichMatrix::from_pathway(&p)` | Construction. Rows: only entities involved in reactions that are not marked `boundary`. |
| `shape() -> (usize, usize)` | (metabolites, reactions) |
| `to_dense() -> DMatrix<f64>` | Dense `nalgebra` matrix |
| `rank() -> usize` | Numerical rank (SVD) |
| `null_space() -> DMatrix<f64>` | Orthonormal basis of `S v = 0`; columns correspond to `reactions` |
| `conservation_relations() -> DMatrix<f64>` | Basis of the left null space `Sᵀ y = 0`; columns correspond to `species` |
| `net_rates(&flux) -> Vec<f64>` | Net production rate `S v` |

`stoich::null_space(&DMatrix<f64>) -> DMatrix<f64>` computes the null space of an arbitrary matrix (via eigendecomposition of `AᵀA`). This is intended for small to medium-sized networks; it is too slow for genome-scale models.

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

`fba::…` – linear programs using `good_lp` (pure Rust `microlp` backend).

### `FbaOptions`

| Field | Default | Meaning |
|---|---|---|
| `default_bound: f64` | `1000.0` | Bound for unset flux limits |
| `maximize: Option<bool>` | `None` | Overrides the objective sense; if `None`, `extra["sbml_objective_sense"]` applies, otherwise maximization |
| `bound_cap: Option<f64>` | `None` | Clamps all bounds to `[-cap, cap]` (workaround for false "infeasible" results) |

### Functions

| Function | Return Type | Description |
|---|---|---|
| `fba(&p, &opts)` | `FbaResult { objective, fluxes: BTreeMap<String,f64> }` | Maximizes/minimizes Σ `objective · v` subject to `S v = 0` and flux bounds. |
| `fva(&p, &opts, fraction)` | `BTreeMap<String,(f64,f64)>` | Minimum and maximum flux of each reaction at least at `fraction ×` optimum (`1.0` = strict). Tolerance: `1e-7 · max(1, |opt|)`. |
| `single_reaction_knockouts(&p, &opts)` | `BTreeMap<String, Option<f64>>` | Objective value after knocking out each reaction; `None` = infeasible. |
| `single_gene_knockouts(&p, &opts)` | `BTreeMap<String, Option<f64>>` | Same for each gene (`knockout_gene`). |
| `essential_reactions(&p, &opts, threshold)` | `Vec<String>` | Reactions whose deletion reduces the optimum below `threshold ×` wild-type or makes the model infeasible. |

All functions return `Error::Solver` if the model is infeasible or unbounded; the error message suggests `bound_cap` as a remedy. A model requires at least one reaction with `objective != 0` (`set_objective`).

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
| `seq::formula_from_sdf(&str) -> Result<(String, f64)>` | Molecular formula (Hill notation) and mass (g/mol) from an SDF record. Only explicitly listed atoms are counted. |
| `seq::gc_content(&str) -> f32` | GC fraction 0…1. |
| `Pathway::attach_sdf(entity, sdf_text)` | Stores formula and mass on the entity. |
| `Pathway::attach_fasta(BufRead) -> Result<usize>` | Matches FASTA entries and returns the count of entities assigned a new sequence. |
| `Pathway::write_fasta(Write) -> Result<usize>` | Writes all sequences (header: ID and name); returns the count written. |

**Matching rules for `attach_fasta`** – only entities of kinds `Gene`, `Rna`, `Protein`, `Enzyme`, and `Other` receive sequences, and only if they do not already have one. An entry matches if its ID is identical to the entity ID, a whitespace-separated token in `name`, or an xref (`id` or `db:id`). An unprefixed ID (`10`) also matches the local part of a prefixed name (`hsa:10`); a prefixed ID (`hsa:10`) never matches `mmu:10`.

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

`xml::{Element, Node}` is the internal tree layer built on `quick-xml`, publicly exposed for custom format modules, etc.

| Member | Description |
|---|---|
| `Element { name, attrs, children }` | Qualified name, attributes, children (`Node::Element` / `Node::Text`) |
| `Element::parse(&str) -> Result<Element>` | Parses a document; iterative, maximum depth 256. |
| `new`, `with_attr`, `with_text`, `with_child`, `set_attr`, `push` | Construction |
| `attr(key)` | Looks up attribute by full name, then by local name (`rdf:ID` ≙ `ID`) |
| `child(local)`, `children_named(local)`, `elements()`, `descendants()` | Navigation by local name |
| `local_name()`, `text()` | Local name, concatenated text |
| `to_xml_string()`, `to_document()` | Output without/with XML declaration (indented) |

---

## 12. Recipes

**Convert a KEGG pathway to SBML and back**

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

**Command-line tools** (examples): `cargo run --release --example check file.xml` reads and validates a file and writes it to all formats; `resolve` resolves KEGG identifiers using flatfiles; `export` writes GraphML and GML (optionally as a species graph with an `ignore` list); `compare` reads multiple model files (including `.gz`/`.mat`), compares them to the first, and runs FBA; `meta` displays the file header; `recon` and `recon_fba` load RECON1; `fuzz` tests robustness; `xcheck` exports data for cross-checking with scipy.

---

## 13. Limitations and FAQ

**Why am I missing relations after conversion?** SBML, BioPAX, and COBRA JSON do not support KGML relations. They remain in the `Pathway` struct, but are not written out.

**Why is stoichiometry from KGML always 1?** KGML does not contain coefficients. Set them with `set_stoichiometry` if known.

**FBA reports "infeasible" even though the model is feasible.** For very large bounds (±999999), the simplex solver `microlp` can falsely fail. Set `FbaOptions::bound_cap` (e.g., `Some(1e5)`).

**How large can models be?** Reading and writing RECON1 (3741 reactions) takes under a second, and FBA takes about one second. FVA and knockout scans solve one LP per reaction or gene and take proportionally longer on genome-scale models. Null space and conservation relations are dense calculations intended for small to medium-sized networks.

**Why does my KGML only show `cpd:C00033`?** KGML only contains identifiers. Names, formulas, and equations can be loaded [using the KEGG flatfiles](#resolving-kegg-names).

**Can I read GraphML or GML back in?** No, both are write-only output formats for visualization and network analysis.

**Can I read Turtle/N-Triples (BioPAX)?** No, only RDF/XML. Level 2 is rejected.

**Is the GPML writer compatible with PathVisio?** The output follows GPML 2013a and can be read back in, though it has not been validated against the XSD or tested in PathVisio.

**Thread safety.** All types are plain data structures with no global state; `&Pathway` can be safely read across multiple threads.

**License.** MIT License.