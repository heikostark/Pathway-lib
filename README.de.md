# pathwaykit

**Eine Rust-Bibliothek zum Lesen, Schreiben, Konvertieren, Bearbeiten und Analysieren biologischer Pathways und stoffwechselmodelle** in den Formaten

| Format | Lesen | Schreiben | Bemerkung |
|---|---|---|---|
| **KGML** (KEGG Markup Language) | ✅ | ✅ | KGML 0.7.x, alle Eintragstypen, Relationen, Reaktionen, Graphics |
| **SBML** | ✅ Level 2 und 3 | ✅ Level 3 Version 1 | inkl. FBC-Paket (Flussgrenzen, Zielfunktion, Gen-Regeln), MIRIAM-Annotationen |
| **BioPAX** | ✅ Level 3 (RDF/XML) | ✅ Level 3 | Physical Entities, Konversionen, Katalyse, Xrefs, Compartments, Sequenzen |
| **GPML** (PathVisio / WikiPathways) | ✅ 2007 – 2013a | ✅ 2013a | Zeichnung wird in Reaktionen und Relationen übersetzt |
| **COBRA JSON** (COBRApy / BiGG) | ✅ | ✅ | über `serde_json` |
| **MATLAB MAT** (COBRA Toolbox, Level 5) | ✅ | – | Modell-Struct mit `S`, `rxns`, `mets`, …; unkomprimiert und `miCOMPRESSED` |
| **GraphML** | – | ✅ | für Cytoscape, Gephi, yEd, NetworkX, igraph; bipartiter oder Spezies-Graph |
| **GML** | – | ✅ | Graph Modelling Language, gleiche Graphen wie GraphML, 7-Bit-sauber |

Die **Formaterkennung** wertet den Dokumentkopf aus, nicht nur den Wurzelnamen: KGML am `DOCTYPE` (`www.genome.jp/kegg/xml/KGML…`), GPML am Namespace (`genmapp.org/GPML/…`, `pathvisio.org/GPML/…`), SBML und BioPAX an ihren Namespaces. Eine fremde XML-Datei mit Wurzel `pathway`/`Pathway` wird als `Unknown` gemeldet. `detect_format_bytes` versteht auch gzip und MAT; `detect_format_info` liefert Kopf-Version, Warnungen (z. B. SBML Level 1, BioPAX Level 2) und die Evidenz (Einzelheiten in der Dokumentation).

Alle Formate können zusätzlich **gzip-komprimiert** (`.xml.gz`, `.json.gz`, `.mat.gz`) gelesen werden; `read_file` und `read_bytes` erkennen das selbst.

Alle Formate werden in **ein gemeinsames Modell** (`Pathway`) gelesen. Dadurch lassen sich Dateien
direkt zwischen den Formaten konvertieren, mit denselben Funktionen bearbeiten und mit denselben
Algorithmen analysieren.

> 📘 Die vollständige Funktionsreferenz steht in **[docs/DOKUMENTATION.de.md](docs/DOKUMENTATION.de.md)**.

---

## Inhaltsverzeichnis

1. [Funktionsumfang](#funktionsumfang)
2. [Installation](#installation)
3. [Schnellstart](#schnellstart)
4. [Das gemeinsame Modell](#das-gemeinsame-modell)
5. [Formate im Überblick](#formate-im-überblick)
6. [Pathways bearbeiten](#pathways-bearbeiten)
7. [Analyse](#analyse)
8. [Sequenzen und Chemie](#sequenzen-und-chemie)
9. [Architektur und verwendete Crates](#architektur-und-verwendete-crates)
10. [Qualitätssicherung](#qualitätssicherung)
11. [Leistung](#leistung)
12. [Einschränkungen](#einschränkungen)
13. [Projektstruktur](#projektstruktur)

---

## Funktionsumfang

- **Ein-/Ausgabe** in fünf Formaten sowie MATLAB-MAT-Dateien (nur lesen), GraphML und GML (nur schreiben) und gzip, mit automatischer Formaterkennung (`read_str`, `read_file`)
  und Direktkonvertierung (`convert`, `write_string`).
- **Gemeinsames Modell** mit Metadaten (Beschreibung, Version, Datumsangaben, Autoren, Lizenz, Datenquelle, Links) sowie Entitäten (Metabolite, Gene, Proteine, Komplexe, Gruppen, Maps),
  Reaktionen (Stöchiometrie, Modifier, Flussgrenzen, Zielfunktion, Gen-Regeln), Relationen,
  Compartments, Cross-References (`Xref`) und Layout-Informationen. Das Modell ist
  `serde`-fähig und kann als JSON gespeichert werden.
- **Bearbeiten** mit konsistenter Referenzpflege: Hinzufügen, Entfernen und Umbenennen von
  Entitäten, Reaktionen und Compartments, Stöchiometrie und Modifier ändern, Reaktionen umkehren
  oder in Hin-/Rückreaktion aufteilen, Flussgrenzen und Zielfunktion setzen, Gen- und
  Reaktions-Knockouts, Waisen entfernen, Teil-Pathways extrahieren, Pathways zusammenführen und
  mit Präfix versehen.
- **Graphanalyse** (`petgraph`): bipartiter Graph und Spezies-Graph, kürzeste Pfade, Komponenten,
  Zyklen, Netzwerk-Expansion („scope“), Sackgassen-Metabolite.
- **Lineare Algebra** (`sprs`, `nalgebra`): dünnbesetzte Stöchiometriematrix, Rang, Nullraum
  (Steady-State-Modi), Erhaltungsrelationen, Nettoraten.
- **Optimierung** (`good_lp`): Flux Balance Analysis (FBA), Flux Variability Analysis (FVA),
  Knockout-Scans für Reaktionen und Gene, essentielle Reaktionen.
- **Sequenzen und Chemie** (`bio`, `bio_files`): FASTA-Sequenzen an Gene hängen und exportieren,
  GC-Gehalt, Summenformel und Masse aus SDF-Dateien.
- **Robust**: keine Panics bei fehlerhaften oder manipulierten Eingaben (Fuzz-getestet),
  Verschachtelungstiefe begrenzt, klare Fehlertypen.

## Installation

Die Bibliothek ist ein normales Cargo-Projekt (Rust ≥ 1.85, Edition 2024).

```toml
[dependencies]
pathwaykit = { path = "pfad/zu/pathwaykit" }
```

Bauen und testen:

```bash
cargo build --release
cargo test
cargo run --release --example quickstart
```

Für den LP-Solver wird das **reine Rust-Backend `microlp`** verwendet. Es wird kein C- oder
C++-Compiler benötigt. Hinweise zu sehr großen Modellen stehen unter
[Einschränkungen](#einschränkungen).

## Schnellstart

```rust
use pathwaykit::{Format, read_file, write_string};

fn main() -> pathwaykit::Result<()> {
    // Format wird automatisch erkannt (KGML, SBML, BioPAX, GPML oder COBRA JSON)
    let mut pathway = read_file("hsa00010.xml")?;
    println!("{}: {} Entitäten, {} Reaktionen",
        pathway.name, pathway.entities.len(), pathway.reactions.len());

    // Bearbeiten
    pathway.knockout_reaction("rn:R00299")?;

    // In ein anderes Format schreiben
    std::fs::write("hsa00010.sbml", write_string(&pathway, Format::Sbml)?)?;
    Ok(())
}
```

Ein vollständiges, lauffähiges Beispiel (Modell aufbauen, analysieren, Knockout, Konvertierung)
liegt in `examples/quickstart.rs`:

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

## Das gemeinsame Modell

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
├── relations    : Vec<Relation>         from, to, kind, subtypes   (z. B. KGML PPrel/ECrel)
├── parameters   : BTreeMap<String,f64>  globale numerische Parameter (SBML)
└── extra        : BTreeMap<String,String> formatspezifische Zusatzinformationen
```

`EntityKind`: `Compound`, `Gene`, `Rna`, `Protein`, `Enzyme`, `Complex`, `Group`, `Map`, `Other`.

Formatspezifische Informationen, die kein eigenes Feld haben (zum Beispiel der originale
KGML-Typ `ortholog`), werden in `extra` aufbewahrt und beim Schreiben desselben Formats
wiederhergestellt.

## Formate im Überblick

| Konzept im Modell | KGML | SBML | BioPAX L3 | GPML | COBRA JSON |
|---|---|---|---|---|---|
| Entity | `entry` | `species` / `fbc:geneProduct` | `SmallMolecule`, `Protein`, `Dna`, `Rna`, `Complex`, `PhysicalEntity` | `DataNode`, `Group`, `Label` | `metabolites`, `genes` |
| Reaction | `reaction` | `reaction` | `BiochemicalReaction` / `Conversion` | Linie zwischen Metaboliten | `reactions` |
| Modifier | Enzym-Eintrag (`reaction`-Attribut) | `modifierSpeciesReference` | `Catalysis` / `Control` | Katalyse-Pfeil auf Anker | – |
| Relation | `relation` (+ `subtype`) | – | – | übrige Linien | – |
| Stöchiometrie | – (immer 1) | ✅ | ✅ (`Stoichiometry`) | – (immer 1) | ✅ |
| Flussgrenzen / Ziel | – | ✅ (FBC) | – | – | ✅ |
| Gen-Regel | – | ✅ (FBC) | – | – | ✅ |
| Compartment | – | ✅ | `CellularLocationVocabulary` | – | ✅ |
| Layout | `graphics` | – | – | ✅ | – |
| Xrefs | aus KEGG-Namen | `bqbiol:is` (identifiers.org) | `UnificationXref` | `Xref` | `annotation` |

Beim Konvertieren gehen Informationen verloren, die das Zielformat nicht darstellen kann
(z. B. KGML-Relationen beim Schreiben von SBML). Details zu jedem Format stehen in der
[Dokumentation](docs/DOKUMENTATION.de.md#6-formate-im-detail).

## Metatool, Elementary Modes, Layout und Stile (0.8)

* **Metatool** (`Format::Metatool`, Modul `metatool`): liest und schreibt die Eingabedateien von
  [Metatool](https://pinguin.biologie.uni-jena.de/bioinformatik/networks/metatool/metatool5.1/metatool5.1.html)
  (`-ENZREV`, `-ENZIRREV`, `-METINT`, `-METEXT`, `-CAT`; Kommentare, Brüche, Dezimalzahlen).
  `read_str` / `read_file` erkennen das Format automatisch. Externe Metabolite werden zu Entitäten
  mit `boundary = true`. `metatool::write` liefert zusätzlich Warnungen über erfundene oder
  verworfene Informationen (offene und blockierte Reaktionen).
* **Elementary Modes** (`efm::compute`): minimale Fließgleichgewichts-Flussmuster (Tableau-Algorithmus
  mit kombinatorischem Adjazenztest; reversible Reaktionen werden aufgespalten, futile Zyklen entfernt).
  Liefert die Flussvektoren und die Netto-Umsetzung der Boundary-Spezies je Modus.
* **Layout** (`layout`): Schichtenlayout für azyklische Netze, kräftebasiertes Layout bei Zyklen,
  Layout aus Dateikoordinaten, `place_missing` für bearbeitete Netze und `align` zum Drehen der Map
  (horizontal / vertikal). Verwendet die kleinen Typen `geom::{Point, Rect}`, kein GUI-Toolkit.
* **Routing** (`routing`): gerade, rechtwinklige, gestufte, gekrümmte und hindernisvermeidende
  (`Smart`) Linien zwischen zwei Punkten.
* **Paletten** (`palette`): vorgefertigte Farben je Entitätstyp (Distinct, KEGG, SBML, WikiPathways,
  Escher, farbenblindsicher, Graustufen) als RGB-Tripel.
* **Stile** (`style`): grafische Eigenschaften einzelner Elemente (Farben, Form, Größe,
  Beschriftungsposition, Sichtbarkeit) in `extra`.
* **KEGG-Map-Sets** (`keggset`): führt die KGML-Dateien einer Map-Nummer (`hsa`, `ko`, `ec`, `rn`) zu
  einem Pathway zusammen.
* **Helfer**: `genes` (Genregeln, Gen löschen samt abhängiger Reaktionen), `gzip_bytes`, `gunzip_text`.

## KEGG-Namen auflösen

KGML enthält nur Kennungen. Mit den KEGG-Flatfiles (`compound`, `glycan`, `reaction`, `enzyme`, plain oder `.gz`) werden
Namen, Synonyme, Formeln, Massen, EC-Nummern, Xrefs und die Stöchiometrie aus den Reaktionsgleichungen nachgeladen:

```rust
use pathwaykit::{KeggDb, ResolveOptions, read_file};

# fn demo() -> pathwaykit::Result<()> {
let db = KeggDb::from_files(&["compound", "glycan", "reaction", "enzyme"])?;
let mut p = read_file("hsa00010.xml")?;
let report = p.resolve_kegg_names(&db, &ResolveOptions::default());
println!("{}", p.entity("40").unwrap().label());       // "Acetate" statt "cpd:C00033"
println!("nicht gefunden: {:?}", report.unresolved_entities);
# Ok(()) }
```

Die Kennungen bleiben erhalten (KGML wird unverändert zurückgeschrieben); SBML, BioPAX, GPML, COBRA JSON, GraphML und
GML verwenden den lesbaren Namen. Es funktioniert auch für Modelle mit KEGG-Xrefs (BiGG/COBRA).

## Graph-Export (GraphML und GML)

```rust
use pathwaykit::{GraphKind, GraphOptions, Format, gml, graphml, read_file, write_string};

# fn demo() -> pathwaykit::Result<()> {
let p = read_file("e_coli_core.json.gz")?;
std::fs::write("netz.graphml", write_string(&p, Format::GraphMl)?)?;   // bipartiter Graph
// Spezies-Graph ohne Währungsmetabolite
let opts = GraphOptions { kind: GraphKind::Species, ignore: vec!["atp_c".into(), "h2o_c".into()], relations: true };
gml::write_file_with(&p, "spezies.gml", &opts)?;
# Ok(()) }
```

Beide Formate enthalten alle Knoten- und Kantenattribute (Name, Typ, Compartment, Formel, Flussgrenzen,
Gen-Regel, Koordinaten, Stöchiometrie, …) sowie die Metadaten des Pathways. Sie sind reine Ausgabeformate
und können nicht gelesen werden.

## Pathways bearbeiten

```rust
use pathwaykit::{Entity, EntityKind, Reaction, StoichRef};

# fn demo(p: &mut pathwaykit::Pathway) -> pathwaykit::Result<()> {
p.add_entity(Entity::new("D", "Metabolit D", EntityKind::Compound))?;

let mut r = Reaction::new("R4", false);
r.reactants.push(StoichRef::new("C", 1.0));
r.products.push(StoichRef::new("D", 2.0));
p.add_reaction(r)?;

p.rename_entity("D", "D_neu")?;          // aktualisiert alle Verweise, auch in Gen-Regeln
p.set_bounds("R4", Some(0.0), Some(50.0))?;
let (fwd, rev) = p.split_reversible("R2")?;
let sub = p.subpathway(&["R1", "R2"])?;  // Teilnetz mit allen referenzierten Entitäten
# Ok(()) }
```

Alle Änderungen prüfen ihre Argumente und liefern bei Fehlern (unbekannte oder doppelte IDs,
ungültige Grenzen) einen `Error` zurück, ohne den Pathway halb zu verändern. `merge` ist
atomar.

## Analyse

```rust
use pathwaykit::{fba::{FbaOptions, fba, fva}, graph, stoich::StoichMatrix};

# fn demo(p: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
let opts = FbaOptions::default();
let result = fba(p, &opts)?;                       // optimaler Zielfunktionswert + Flüsse
let ranges = fva(p, &opts, 1.0)?;                  // min/max jeder Reaktion im Optimum
let route  = graph::shortest_path(p, "A", "C", &["ATP", "H2O"]);
let s      = StoichMatrix::from_pathway(p);
println!("Rang {}, Steady-State-Modi {}", s.rank(), s.null_space().ncols());
# Ok(()) }
```

## Sequenzen und Chemie

```rust
# fn demo(p: &mut pathwaykit::Pathway) -> pathwaykit::Result<()> {
let file = std::io::BufReader::new(std::fs::File::open("genes.fasta")?);
let n = p.attach_fasta(file)?;                     // Sequenzen anhand von IDs/Namen zuordnen
p.attach_sdf("glc", &std::fs::read_to_string("glucose.sdf")?)?;   // Formel und Masse
p.write_fasta(std::fs::File::create("out.fasta")?)?;
# Ok(()) }
```

## Architektur und verwendete Crates

| Crate | Verwendung |
|---|---|
| `quick-xml` | XML-Parser und -Writer; eigene schlanke Baumschicht (`xml.rs`) für KGML, SBML, BioPAX und GPML |
| `serde`, `serde_json` | JSON-Serialisierung des Modells, COBRA-JSON-Format |
| `petgraph` | Graphen, kürzeste Pfade, Komponenten, starke Zusammenhangskomponenten |
| `sprs` | dünnbesetzte Stöchiometriematrix |
| `nalgebra` | Dichte Matrizen, Rang, Eigenzerlegung für Nullräume |
| `good_lp` (`microlp`) | lineare Programme für FBA/FVA |
| `bio` (rust-bio) | FASTA-Ein-/Ausgabe, GC-Gehalt |
| `bio_files` | SDF-Parser (Formel und Masse) |
| `flate2` | gzip- und zlib-Dekompression (`.gz`, MAT-Dateien) |
| `thiserror` | Fehlertypen |

```text
 Datei ──► kgml / sbml / biopax / gpml / cobra_json ──► Pathway ──► edit / graph / stoich / fba / seq
                                                          │
 Datei ◄── write_string(format) ◄─────────────────────────┘
```

## Qualitätssicherung

- **65 Tests** und ein Doctest: Roundtrips, Konvertierungen zwischen allen Formaten, Randfälle,
  Editierfunktionen, Analysen, Regressionstests für gefundene Fehler.
- **KEGG**: die vier Glykolyse-Maps (`ec`, `hsa`, `ko`, `rn` 00010) werden vollständig gelesen (Einträge, Relationen, Reaktionen); die Flatfiles `compound`/`glycan`/`reaction`/`enzyme` werden geparst und gegen eine unabhängige Zählung geprüft.
- **e_coli_core** (BiGG) als JSON, SBML und MAT, jeweils plain und `.gz`: alle sechs Dateien liefern dasselbe Modell (72 Metabolite, 137 Gene, 95 Reaktionen, FBA-Optimum 0,873922); die MAT-Matrix stimmt mit scipy überein.
- **Echte Dateien**: sechs KEGG-KGML-Dateien (verschiedene Organismen und Pathway-Typen), eine
  WikiPathways-GPML-Datei sowie das Modell **RECON1** (SBML 14,5 MB und COBRA JSON, 2766
  Metabolite, 1905 Gene, 3741 Reaktionen; beide Dateien ergeben dasselbe Modell).
- **Numerische Gegenprüfung**: FBA/FVA/Rang gegen `scipy` (HiGHS) an 40 Zufallsnetzwerken und an
  RECON1 – keine Abweichungen.
- **Fuzzing**: knapp 1000 abgeschnittene oder manipulierte Eingaben, keine Panics.

```bash
cargo test                                   # alle Tests
cargo run --release --example fuzz tests/data   # Robustheitsprüfung
cargo run --release --example check datei.xml   # Datei lesen, validieren, in alle Formate schreiben
```

## Leistung

Messwerte im Release-Build für RECON1 (3741 Reaktionen):

| Vorgang | Dauer (ca.) |
|---|---|
| SBML lesen (14,5 MB) | 0,4 – 0,7 s |
| COBRA JSON lesen (4 MB) | 0,07 – 0,16 s |
| FBA (`microlp`) | 0,6 – 1,1 s |

## Einschränkungen

- **Interpretation statt 1:1-Abbildung**: KGML und GPML sind Zeichnungen und enthalten keine
  Stöchiometrie; sie wird als 1 angenommen. Beim Schreiben in Formate ohne Relationen
  (SBML, BioPAX, COBRA JSON) gehen KGML-Relationen verloren.
- **SBML**: Kinetische Gesetze, Regeln, Ereignisse und Einheiten werden nicht ausgewertet. Ein
  Gen, das in einer Gen-Regel vorkommt, wird als `fbc:geneProduct` geschrieben und kann nicht
  zusätzlich Modifier sein.
- **KEGG-Namen**: nur Kennungen, die in den geladenen Flatfiles stehen (`ko:`- und Gen-Kennungen haben keine Datenbank; Gene erhalten ersatzweise das Symbol aus der Karte).
- **MAT**: nur Lesen, nur Level 5 (`-v5`/`-v7`); MAT v7.3 (HDF5) wird abgelehnt. Gen-Namen fehlen in MAT-Dateien (nur IDs).
- **BioPAX**: nur Level 3 und nur RDF/XML. Level 2 wird mit einer Fehlermeldung abgelehnt.
- **GPML**: Shapes, States, Infobox und das eingebettete BioPAX werden nicht übernommen. Die
  geschriebene GPML-2013a-Datei wurde nur durch Wiedereinlesen geprüft, nicht gegen das XSD
  validiert oder in PathVisio geöffnet.
- **FBA**: Der Solver `microlp` kann bei sehr großen Schranken (z. B. ±999999 in BiGG-Modellen) in
  Einzelfällen fälschlich „infeasible“ melden. Abhilfe: `FbaOptions::bound_cap`
  (z. B. `Some(1e5)`); das kann das Optimum verändern, wenn die Schranke tatsächlich erreicht
  wird. Für sehr große Modelle ist ein robusterer Solver (z. B. HiGHS über `good_lp`) vorzuziehen.
- **Nullraum** und **Erhaltungsrelationen** nutzen eine dichte Eigenzerlegung und sind für kleine
  bis mittlere Netze gedacht, nicht für genomweite Modelle.
- **Summenformel aus SDF** zählt nur explizit angegebene Atome (implizite Wasserstoffe fehlen).
- **Lizenz**: MIT.

## Projektstruktur

```text
pathwaykit/
├── Cargo.toml
├── README.md                 diese Datei
├── docs/
│   └── DOKUMENTATION.de.md      vollständige Funktions- und Formatreferenz
├── src/
│   ├── lib.rs                Einstiegspunkt, Konvertierung, `read_*`/`write_*`
│   ├── detect.rs             Formaterkennung aus DOCTYPE / Namespaces
│   ├── model.rs              gemeinsames Datenmodell
│   ├── error.rs              Fehlertyp
│   ├── xml.rs                XML-Baum auf Basis von quick-xml
│   ├── kgml.rs  sbml.rs  biopax.rs  gpml.rs  cobra_json.rs  mat.rs   Formate
│   ├── graphml.rs  gml.rs  export.rs   Graph-Export (GraphML, GML)
│   ├── keggdb.rs             KEGG-Flatfiles und Namensauflösung
│   ├── edit.rs               Bearbeitungsfunktionen
│   ├── graph.rs              petgraph-Analysen
│   ├── stoich.rs             Stöchiometriematrix, Nullräume
│   ├── fba.rs                FBA, FVA, Knockouts
│   └── seq.rs                FASTA und SDF
├── tests/                    Integrationstests und Testdaten (tests/data)
└── examples/                 quickstart, check, compare, meta, export, resolve, fuzz, recon, recon_fba, xcheck
```
