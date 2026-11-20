# pathwaykit – Dokumentation

Vollständige Referenz aller öffentlichen Typen und Funktionen. Einen Überblick gibt die
[README](../README.md). Alle Beispiele sind mit `use pathwaykit::…` lauffähig; das zusammenhängende
Beispiel steht in `examples/quickstart.rs`.

## Inhalt

1. [Konzepte](#1-konzepte)
2. [Ein- und Ausgabe (`lib.rs`)](#2-ein--und-ausgabe)
3. [Das Modell (`model`)](#3-das-modell)
4. [Fehlerbehandlung (`error`)](#4-fehlerbehandlung)
5. [Bearbeiten (`edit`)](#5-bearbeiten)
6. [Formate im Detail](#6-formate-im-detail)
7. [Graphanalyse (`graph`)](#7-graphanalyse)
8. [Stöchiometrie (`stoich`)](#8-stöchiometrie)
9. [Optimierung (`fba`)](#9-optimierung)
10. [Sequenzen und Chemie (`seq`)](#10-sequenzen-und-chemie)
11. [XML-Baum (`xml`)](#11-xml-baum)
12. [Rezepte](#12-rezepte)
13. [Grenzen und häufige Fragen](#13-grenzen-und-häufige-fragen)

---

## 1. Konzepte

**Ein Modell für alle Formate.** Jede Datei wird in einen `Pathway` gelesen und kann von dort in
jedes Format geschrieben werden. Das Modell ist bewusst eine Vereinigungsmenge: KGML und GPML liefern
Layout und Relationen, SBML und COBRA JSON liefern Stöchiometrie, Flussgrenzen und Gen-Regeln,
BioPAX liefert Xrefs, Sequenzen und Katalyse.

**IDs.** Entitäten, Reaktionen und Compartments teilen sich einen gemeinsamen ID-Raum; eine ID darf
nur einmal vorkommen (`Error::DuplicateId`). Die Funktionen in `edit` halten alle Verweise
konsistent.

**Metabolit, Gen, Enzym.** Gene und Enzyme sind Entitäten (`EntityKind::Gene`, `Enzyme`, …). In
Reaktionen erscheinen sie als *Modifier* (`Reaction::modifiers`) oder – bei Verwendung von
Gen-Regeln – über den Text `gene_rule`.

**Flussgrenzen.** `lower_bound`/`upper_bound` sind `Option<f64>`. `None` bedeutet „nicht gesetzt“;
`Reaction::bounds(default_bound)` löst das auf (reversibel: `-default…+default`, sonst `0…default`).

---

## 2. Ein- und Ausgabe

Freie Funktionen der Crate-Wurzel.

| Funktion | Beschreibung |
|---|---|
| `detect_format(xml: &str) -> Result<Format>` | Erkennt das Format am Wurzelelement (`pathway` → KGML, `sbml`, `rdf:RDF` → BioPAX, GPML-`Pathway`) bzw. an JSON-Inhalt. |
| `read_str(xml: &str) -> Result<Pathway>` | Liest einen Text; das Format wird automatisch erkannt. |
| `read_file(path) -> Result<Pathway>` | Wie `read_str`, liest aber eine Datei. |
| `write_string(p: &Pathway, format: Format) -> Result<String>` | Serialisiert in das gewünschte Format. |
| `write_file(p, path, format) -> Result<()>` | Schreibt direkt in eine Datei. |
| `convert(xml: &str, to: Format) -> Result<String>` | Kurzform: lesen, dann in `to` schreiben. |

`Format` hat die Werte `Kgml`, `Sbml`, `BioPax`, `CobraJson`, `Gpml` und `Unknown` (nur als
`Pathway::source` zulässig, nicht zum Schreiben).

```rust
use pathwaykit::{Format, read_file, write_file, convert};

fn main() -> pathwaykit::Result<()> {
    let p = read_file("hsm00300.xml")?;               // KGML
    write_file(&p, "hsm00300.sbml", Format::Sbml)?;
    write_file(&p, "hsm00300.owl",  Format::BioPax)?;
    let gpml = convert(&std::fs::read_to_string("hsm00300.xml")?, Format::Gpml)?;
    println!("{} Bytes GPML", gpml.len());
    Ok(())
}
```

Jedes Formatmodul bietet außerdem `read_str`, `read_file`, `write_string` und `write_file`
(`pathwaykit::kgml::read_str(…)` usw.), wenn das Format bekannt ist und keine Erkennung nötig ist.
Das Modell selbst lässt sich mit `Pathway::to_json` / `Pathway::from_json` als JSON sichern (nicht
zu verwechseln mit dem COBRA-JSON-Format).

---

## 3. Das Modell

### `Pathway`

| Feld | Typ | Bedeutung |
|---|---|---|
| `id`, `name` | `String` | Kennungen |
| `title` | `Option<String>` | Anzeigename |
| `organism` | `Option<String>` | z. B. KEGG-Kürzel `hsa` |
| `source` | `Format` | Ursprungsformat |
| `compartments` | `Vec<Compartment>` | |
| `entities` | `Vec<Entity>` | |
| `reactions` | `Vec<Reaction>` | |
| `relations` | `Vec<Relation>` | |
| `parameters` | `BTreeMap<String, f64>` | globale Parameter (SBML) |
| `extra` | `BTreeMap<String, String>` | formatspezifische Zusatzwerte (siehe 3.7) |

Methoden:

| Methode | Beschreibung |
|---|---|
| `Pathway::new(id, name)` | leeres Modell |
| `entity(id)`, `entity_mut(id)` | Suche; `Option<&Entity>` bzw. `Option<&mut Entity>` |
| `reaction(id)`, `reaction_mut(id)` | dasselbe für Reaktionen |
| `compartment(id)` | Suche nach Compartment |
| `validate() -> Result<()>` | prüft doppelte IDs und alle Verweise (Reaktionsteilnehmer, Modifier, Compartments, Komponenten, Relationen) |
| `to_json() -> Result<String>` / `from_json(&str)` | Modell ↔ JSON |

Direkte Änderungen an den öffentlichen Feldern sind möglich, umgehen aber die Prüfungen aus
[`edit`](#5-bearbeiten); danach `validate()` aufrufen.

### `Entity`

| Feld | Typ | Bedeutung |
|---|---|---|
| `id`, `name` | `String` | ID und Name (bei KGML: KEGG-Kennungen wie `cpd:C00031`, durch Leerzeichen getrennt) |
| `kind` | `EntityKind` | Art |
| `compartment` | `Option<String>` | Compartment-ID |
| `initial_amount` | `Option<f64>` | Anfangsmenge/-konzentration (SBML) |
| `charge` | `Option<i32>` | Ladung |
| `boundary` | `bool` | Randbedingung (wird bei Bilanzen ignoriert) |
| `xrefs` | `Vec<Xref>` | Datenbankverweise |
| `graphics` | `Option<Graphics>` | Layout |
| `components` | `Vec<String>` | Mitglieder von Komplexen/Gruppen |
| `formula` | `Option<String>` | Summenformel |
| `mass` | `Option<f64>` | Masse |
| `sequence` | `Option<String>` | Sequenz (DNA/RNA/Protein) |
| `extra` | `BTreeMap<String, String>` | Zusatzwerte |

Konstruktor: `Entity::new(id, name, kind)`.

`EntityKind`: `Compound` (Standard), `Gene`, `Rna`, `Protein`, `Enzyme`, `Complex`, `Group`, `Map`,
`Other`.

### `Reaction` und `StoichRef`

| Feld | Typ | Bedeutung |
|---|---|---|
| `id`, `name` | `String` | |
| `reversible` | `bool` | |
| `reactants`, `products` | `Vec<StoichRef>` | Teilnehmer mit `entity: String` und `stoichiometry: f64` |
| `modifiers` | `Vec<String>` | Entitäten ohne Stoffumsatz (Enzyme, Gene) |
| `lower_bound`, `upper_bound` | `Option<f64>` | Flussgrenzen |
| `objective` | `f64` | Koeffizient in der Zielfunktion (0 = nicht beteiligt) |
| `gene_rule` | `Option<String>` | Boolesche Regel, z. B. `(g1 and g2) or g3` |
| `xrefs` | `Vec<Xref>` | |
| `extra` | `BTreeMap<String, String>` | |

Konstruktoren und Methoden: `Reaction::new(id, reversible)`, `StoichRef::new(entity, coefficient)`,
`Reaction::bounds(default_bound) -> (f64, f64)`.

### `Relation`

`from`, `to` (Entitäts-IDs), `kind: String` (z. B. `PPrel`, `ECrel`, `mim-catalysis`) und
`subtypes: Vec<(String, String)>` (Name/Wert, z. B. `("activation", "-->")`).

### `Compartment`, `Xref`, `Graphics`

* `Compartment { id, name, size: Option<f64> }`
* `Xref { db, id }` mit `Xref::new(db, id)`; `db` folgt nach Möglichkeit identifiers.org
  (`kegg.compound`, `chebi`, `ncbigene`, `uniprot` …).
* `Graphics { label, x, y, width, height, shape, fg_color, bg_color }` (Pixelkoordinaten)

### 3.7 Schlüssel in `extra`

Diese Werte werden gelesen, beim Schreiben desselben Formats wiederhergestellt und bei der
Konvertierung ignoriert, wenn das Zielformat sie nicht kennt.

| Format | Objekt | Schlüssel |
|---|---|---|
| KGML | Pathway | `kgml_<Attribut>` (z. B. `kgml_org`, `kgml_number`, `kgml_link`) |
| KGML | Entity | `kgml_type` (Originaltyp, z. B. `ortholog`), `kgml_<Attribut>` |
| KGML | Reaction | `kgml_entry` |
| SBML | Pathway | `sbml_level_version`, `sbml_objective_sense` (`maximize`/`minimize`) |
| SBML | Entity | `sbml_initial` (`concentration`), `fbc_label` |
| BioPAX | Reaction | `biopax_direction` |
| GPML | Entity | `gpml_type` |
| GPML | Reaction | `gpml_line`, `gpml_style`, `modifier:<id>` (Pfeiltyp) |
| COBRA JSON | Reaction | `subsystem` |

`sbml_objective_sense` wird von `fba` ausgewertet (siehe [9](#9-optimierung)).

---

## 4. Fehlerbehandlung

Alle Funktionen liefern `pathwaykit::Result<T>` (= `Result<T, pathwaykit::Error>`). `Error`
implementiert `std::error::Error` (`thiserror`).

| Variante | Bedeutung |
|---|---|
| `Xml(String)` | fehlerhaftes XML, zu tiefe Verschachtelung (> 256 Ebenen) |
| `Io(io::Error)` | Datei-/Stream-Fehler (`?` konvertiert automatisch) |
| `Format { format, msg }` | gültiges XML, aber kein gültiges KGML/SBML/BioPAX/GPML-Dokument |
| `UnknownEntity(id)` | Entität existiert nicht |
| `UnknownReaction(id)` | Reaktion existiert nicht |
| `UnknownCompartment(id)` | Compartment existiert nicht |
| `DuplicateId(id)` | ID bereits vergeben |
| `Invalid(msg)` | ungültiges Argument, widersprüchliche Änderung, Parsefehler (SDF, FASTA) |
| `Json(serde_json::Error)` | JSON-Fehler |
| `Solver(msg)` | LP unlösbar, unbeschränkt oder Solverfehler |

Es gibt keine Panics bei ungültigen Eingaben (durch Fuzzing geprüft). Fehlerhafte Änderungen
lassen den `Pathway` unverändert.

```rust
match pathwaykit::read_file("kaputt.xml") {
    Ok(p) => println!("{}", p.name),
    Err(pathwaykit::Error::Format { format, msg }) => eprintln!("{format}: {msg}"),
    Err(e) => eprintln!("Fehler: {e}"),
}
```

---

## 5. Bearbeiten

Alle Funktionen sind Methoden von `Pathway` und prüfen ihre Argumente vorab.

### Entitäten und Compartments

| Methode | Beschreibung |
|---|---|
| `add_entity(entity)` | Fügt hinzu. Fehler: `DuplicateId`, `UnknownCompartment`. |
| `remove_entity(id, cascade) -> Result<Entity>` | Entfernt. Mit `cascade = true` werden Reaktionen entfernt, an denen die Entität als Edukt/Produkt beteiligt ist; sonst Fehler. Modifier-, Komponenten- und Relationsverweise werden immer gelöscht. |
| `rename_entity(old, new)` | Ändert die ID und alle Verweise, auch in Gen-Regeln. |
| `set_compartment(entity, Option<&str>)` | Setzt oder löscht das Compartment. |
| `add_compartment(c)` | Fügt hinzu. |

### Reaktionen

| Methode | Beschreibung |
|---|---|
| `add_reaction(r)` | Alle referenzierten Entitäten müssen existieren. |
| `remove_reaction(id) -> Result<Reaction>` | Entfernt. |
| `rename_reaction(old, new)` | Ändert die ID. |
| `set_stoichiometry(reaction, entity, coefficient, product)` | Setzt oder ergänzt den Koeffizienten auf der Produkt- (`true`) oder Eduktseite; `0` entfernt den Teilnehmer. |
| `add_modifier(reaction, entity)` / `remove_modifier(...)` | Modifier verwalten. |
| `reverse_reaction(id)` | Vertauscht Edukte und Produkte; Flussgrenzen werden gespiegelt. |
| `set_reversible(id, bool)` | Setzt das Flag. |
| `set_bounds(id, lower, upper)` | Setzt Flussgrenzen (`None` = nicht gesetzt); `lower > upper` ist ein Fehler. |
| `set_objective(reaction)` | Macht die Reaktion zur einzigen Zielfunktion (alle anderen auf 0). |
| `split_reversible(id) -> Result<(String, String)>` | Teilt in `<id>_fwd` und `<id>_rev` (irreversibel); gibt beide IDs zurück. |

### Knockouts

| Methode | Beschreibung |
|---|---|
| `knockout_reaction(id)` | Setzt beide Flussgrenzen auf 0. |
| `knockout_gene(gene) -> Result<Vec<String>>` | Blockiert jede Reaktion, deren `gene_rule` ohne dieses Gen falsch wird; Reaktionen, die das Gen nur als Modifier haben (ohne Regel), werden ebenfalls blockiert. Gibt die blockierten Reaktions-IDs zurück. |

`eval_rule(rule: &str, present: &dyn Fn(&str) -> bool) -> Option<bool>` (in `edit`) wertet eine
Gen-Regel (`and`, `or`, Klammern) aus; `None` bei fehlerhafter Regel.

### Struktur

| Methode | Beschreibung |
|---|---|
| `remove_orphans() -> Vec<String>` | Entfernt Entitäten ohne Reaktion, Relation oder Komplexzugehörigkeit. |
| `subpathway(&[&str]) -> Result<Pathway>` | Teilmodell aus den angegebenen Reaktionen samt allen referenzierten Entitäten und Compartments. |
| `merge(&other) -> Result<(usize, usize)>` | Führt ein anderes Modell ein. Gleiche Entitäts-IDs werden vereinigt (Xrefs zusammengeführt, fehlende Felder ergänzt), Reaktionen mit bereits vorhandener ID übersprungen. Atomar. Rückgabe: (neue Entitäten, neue Reaktionen). |
| `prefix_ids(prefix)` | Stellt allen IDs ein Präfix voran (vor `merge` nützlich). |

```rust
use pathwaykit::{Entity, EntityKind, Reaction, StoichRef};

fn demo(p: &mut pathwaykit::Pathway, other: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
    p.add_entity(Entity::new("D", "Metabolit D", EntityKind::Compound))?;
    let mut r = Reaction::new("R4", false);
    r.reactants.push(StoichRef::new("C", 1.0));
    r.products.push(StoichRef::new("D", 2.0));
    p.add_reaction(r)?;

    p.set_stoichiometry("R4", "D", 3.0, true)?;
    p.rename_entity("D", "D_neu")?;
    p.set_bounds("R4", Some(0.0), Some(50.0))?;

    let blocked = p.knockout_gene("g1")?;
    println!("blockiert: {blocked:?}");

    let mut o = other.clone();
    o.prefix_ids("m2_");
    let (ents, reacts) = p.merge(&o)?;
    println!("{ents} Entitäten, {reacts} Reaktionen hinzugefügt");
    p.validate()
}
```

---

## 6. Formate im Detail

### 6.1 KGML

`kgml::{read_str, read_file, write_string, write_file}`

Lesen:
* `<entry>` → `Entity`; `id` = Eintrags-ID, `name` = KEGG-Kennungen (`cpd:…`, `hsa:…`, `ec:…`, `ko:…`),
  `type` → `EntityKind` (`compound`, `gene`/`ortholog`/`enzyme`, `group` → `Group` mit
  `components`, `map`/`pathway` → `Map`, sonst `Other`). Der Originaltyp bleibt in `extra["kgml_type"]`.
* `<graphics>` → `Entity::graphics`.
* KEGG-Kennungen werden zu `Xref`s (`kegg.compound`, `kegg.genes`, `ec-code`, …).
* `<reaction name="rn:…">` → `Reaction`; Typ `reversible`/`irreversible` → `reversible`. Das
  Enzym (Eintrag mit gleicher `id`) wird Modifier. Stöchiometrie ist stets 1.
* `<relation>` → `Relation` mit `kind` (`PPrel`, `ECrel`, `GErel`, `PCrel`, `maplink`, …) und
  `subtype`-Einträgen.

Schreiben: Einträge, Graphics, Reaktionen mit `substrate`/`product`, Relationen. Stöchiometrie,
Flussgrenzen und Gen-Regeln gehen verloren.

### 6.2 SBML

`sbml::{…}` – Level 2 und 3 werden gelesen, Level 3 Version 1 mit FBC-Version 2 geschrieben.

* `<compartment>` → `Compartment`; `<species>` → `Entity` (Compartment, Ladung, Anfangswert,
  `boundaryCondition`), `fbc:geneProduct` → `Entity` (Kind `Gene`).
* `<reaction>`: Edukte/Produkte mit Stöchiometrie, `modifierSpeciesReference` → Modifier,
  `reversible`, `fbc:lowerFluxBound`/`upperFluxBound` (Parameterverweise werden aufgelöst),
  `fbc:geneProductAssociation` → `gene_rule`.
* Alte COBRA-Konvention (`LOWER_BOUND`/`UPPER_BOUND` als Parameter im `kineticLaw`) wird erkannt.
* `fbc:objective` → `Reaction::objective`; Zielrichtung in `extra["sbml_objective_sense"]`.
* Annotationen mit `bqbiol:is` / `isVersionOf` (identifiers.org-URIs) → `Xref`s; werden geschrieben.
* Beim Schreiben werden Flussgrenzen als globale Parameter ausgegeben (Parameter-IDs kollidieren
  nicht mit Modell-IDs).

Nicht ausgewertet: kinetische Gesetze, Regeln, Ereignisse, Einheiten, Funktionsdefinitionen.
Ein Gen, das in einer Gen-Regel vorkommt, wird als `fbc:geneProduct` geschrieben und kann nicht
zusätzlich Modifier sein.

### 6.3 BioPAX

`biopax::{…}` – Level 3, RDF/XML.

Lesen: `SmallMolecule`, `Protein`, `Dna`, `Rna`, `Complex`, `PhysicalEntity` → `Entity`;
`BiochemicalReaction` und andere `Conversion`-Klassen → `Reaction` (Stöchiometrie aus
`Stoichiometry`-Objekten); `Catalysis`/`Control` → Modifier; `*Reference` liefert Formel, Masse,
Sequenz und Xrefs; `CellularLocationVocabulary` → Compartments. Verweise über `rdf:resource` und
verschachtelte Objekte werden aufgelöst, relative URIs mit `xml:base` korrekt zusammengesetzt.
Richtung (`LEFT-TO-RIGHT`, `REVERSIBLE`, …) steht in `extra["biopax_direction"]`.

Schreiben: ein `owl:Ontology`-Kopf, die Entitäten mit Referenzobjekten und Xrefs, Reaktionen mit
Stöchiometrie und Katalyse.

Abgelehnt mit `Error::Format`: BioPAX Level 2 (anderer Namensraum) und Nicht-RDF/XML. Andere
RDF-Serialisierungen (Turtle, N-Triples) werden nicht unterstützt.

### 6.4 GPML

`gpml::{…}` – lesen 2007–2013a, schreiben 2013a.

GPML ist eine Zeichnung. Die Übersetzung in Reaktionen ist daher eine Interpretation:

| GPML | Modell |
|---|---|
| `DataNode` Typ `Metabolite` | `Compound` |
| `GeneProduct`, `Protein`, `Rna`, `Complex`, `Pathway` | `Gene`, `Protein`, `Rna`, `Complex`, `Map` |
| `Group` | Entität mit `components` |
| Linie Metabolit → Metabolit | `Reaction` (reversibel, wenn beide Enden Pfeile haben) |
| Linie, die an einem *Anker* einer Reaktionslinie endet | zusätzlicher Edukt/Produkt (Pfeil auf den Anker) bzw. Modifier (Katalyse, Stimulation, Inhibition) |
| jede andere Linie | `Relation` (`kind` = Pfeilspitze, z. B. `mim-catalysis`) |
| `Label` | `Map`-Entität, wenn eine Linie darauf verweist |

Datenbankverweise (`Xref Database`/`ID`) werden mit identifiers.org-Namen abgeglichen
(z. B. „Entrez Gene“ ↔ `ncbigene`, „ChEBI“ ↔ `chebi`). Koordinaten der Versionen vor 2010
werden durch 15 geteilt. Beim Schreiben entsteht GPML 2013a mit `Interaction`-Elementen.

Nicht übernommen: Shapes, States, Infobox, eingebettetes BioPAX, Literaturverweise; Koeffizienten
werden als 1 geschrieben. Die geschriebene Datei wurde durch Wiedereinlesen geprüft, nicht gegen
das XSD validiert und nicht in PathVisio geöffnet.

### 6.5 COBRA JSON

`cobra_json::{…}` – das Format von COBRApy (`cobra.io.save_json_model`) und BiGG.

`metabolites` → `Entity` (Formel, Ladung, Compartment, Annotation → Xrefs), `genes` → Gene,
`reactions` → `Reaction` (Stöchiometrie aus `metabolites`, Grenzen, `objective_coefficient`,
`gene_reaction_rule`, `subsystem` in `extra`), `compartments` → `Compartment`. Beim Schreiben
entsteht dieselbe Struktur. Dieses Format ist nicht XML; `detect_format` erkennt es an der
JSON-Struktur.

### 6.6 Verlust bei der Konvertierung

| Von → nach | Geht verloren |
|---|---|
| KGML/GPML → SBML/BioPAX/COBRA | Relationen, Layout; Stöchiometrie ist 1 |
| SBML/COBRA → KGML/GPML | Stöchiometrie, Flussgrenzen, Gen-Regeln, Ziel |
| SBML/COBRA → BioPAX | Flussgrenzen, Ziel, Gen-Regeln |
| BioPAX → andere | Details, die das Modell nicht kennt (Provenienz, Evidenz, Pathway-Schritte) |

Entitäten und Reaktionen bleiben bei allen Konvertierungen erhalten (an den echten Beispieldateien
geprüft).

---

## 7. Graphanalyse

`graph::…` – verwendet `petgraph`.

| Funktion | Rückgabe | Beschreibung |
|---|---|---|
| `bipartite_graph(&p)` | `DiGraph<graph::Node, graph::Edge>` | Knoten `Node::Entity(id)` / `Node::Reaction(id)`; Kanten `Substrate`, `Product`, `Modifier`. Reversible Reaktionen erhalten die Gegenkanten. |
| `species_graph(&p, ignore)` | `(DiGraph<String,String>, HashMap<String, NodeIndex>)` | Kante `a → b` mit Reaktions-ID als Gewicht, wenn eine Reaktion `a` verbraucht und `b` erzeugt. `ignore` blendet Entitäten (z. B. ATP, H2O) aus. |
| `shortest_path(&p, from, to, ignore)` | `Option<Vec<(String, Option<String>)>>` | Pfad mit den wenigsten Reaktionen; Elemente sind (Entität, Reaktion, über die sie erreicht wurde), das erste hat `None`. |
| `connected_components(&p)` | `Vec<Vec<String>>` | schwache Zusammenhangskomponenten (größte zuerst); isolierte Entitäten bilden eigene Komponenten. |
| `cycles(&p, ignore)` | `Vec<Vec<String>>` | starke Zusammenhangskomponenten mit mehr als einer Entität im Spezies-Graph. |
| `scope(&p, seeds)` | `(BTreeSet<String>, BTreeSet<String>)` | Netzwerk-Expansion: erreichbare Entitäten und ausgelöste Reaktionen; reversible Reaktionen in beide Richtungen. |
| `dead_ends(&p)` | `(Vec<String>, Vec<String>)` | Metabolite, die nur erzeugt bzw. nur verbraucht werden (ohne Randspezies, unter Berücksichtigung der Reversibilität). |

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

## 8. Stöchiometrie

`stoich::StoichMatrix` – dünnbesetzte Matrix `S` (Zeilen: Metabolite, Spalten: Reaktionen).

| Mitglied | Beschreibung |
|---|---|
| `species: Vec<String>`, `reactions: Vec<String>` | Beschriftung der Zeilen und Spalten |
| `matrix: sprs::CsMat<f64>` | die Matrix (Produkte positiv, Edukte negativ) |
| `StoichMatrix::from_pathway(&p)` | Aufbau. Zeilen: nur Entitäten, die an Reaktionen beteiligt sind und nicht `boundary` sind. |
| `shape() -> (usize, usize)` | (Metabolite, Reaktionen) |
| `to_dense() -> DMatrix<f64>` | dichte `nalgebra`-Matrix |
| `rank() -> usize` | numerischer Rang (SVD) |
| `null_space() -> DMatrix<f64>` | orthonormale Basis von `S v = 0`; Spalten über `reactions` |
| `conservation_relations() -> DMatrix<f64>` | Basis des linken Nullraums `Sᵀ y = 0`; Spalten über `species` |
| `net_rates(&flux) -> Vec<f64>` | Nettoproduktionsrate `S v` |

`stoich::null_space(&DMatrix<f64>) -> DMatrix<f64>` berechnet den Nullraum einer beliebigen Matrix
(über die Eigenzerlegung von `AᵀA`). Das ist für kleine bis mittlere Netze gedacht; für genomweite
Modelle ist es zu langsam.

```rust
use pathwaykit::stoich::StoichMatrix;

fn demo(p: &pathwaykit::Pathway) {
    let s = StoichMatrix::from_pathway(p);
    let (m, n) = s.shape();
    println!("{m}×{n}, Rang {}, Modi {}", s.rank(), s.null_space().ncols());
    println!("Erhaltungsrelationen: {}", s.conservation_relations().ncols());
}
```

---

## 9. Optimierung

`fba::…` – lineare Programme mit `good_lp` (Backend `microlp`, reines Rust).

### `FbaOptions`

| Feld | Standard | Bedeutung |
|---|---|---|
| `default_bound: f64` | `1000.0` | Schranke für nicht gesetzte Flussgrenzen |
| `maximize: Option<bool>` | `None` | überschreibt die Zielrichtung; bei `None` gilt `extra["sbml_objective_sense"]`, sonst Maximierung |
| `bound_cap: Option<f64>` | `None` | beschneidet alle Grenzen auf `[-cap, cap]` (Abhilfe bei falschem „infeasible“) |

### Funktionen

| Funktion | Rückgabe | Beschreibung |
|---|---|---|
| `fba(&p, &opts)` | `FbaResult { objective, fluxes: BTreeMap<String,f64> }` | Optimiert Σ `objective · v` unter `S v = 0` und den Flussgrenzen. |
| `fva(&p, &opts, fraction)` | `BTreeMap<String,(f64,f64)>` | Minimaler und maximaler Fluss jeder Reaktion bei mindestens `fraction ×` Optimum (`1.0` = strikt). Toleranz: `1e-7 · max(1, |opt|)`. |
| `single_reaction_knockouts(&p, &opts)` | `BTreeMap<String, Option<f64>>` | Zielwert nach Ausschalten jeder Reaktion; `None` = unlösbar. |
| `single_gene_knockouts(&p, &opts)` | `BTreeMap<String, Option<f64>>` | dasselbe für jedes Gen (`knockout_gene`). |
| `essential_reactions(&p, &opts, threshold)` | `Vec<String>` | Reaktionen, deren Ausfall das Optimum unter `threshold ×` Wildtyp senkt oder das Modell unlösbar macht. |

Alle Funktionen geben `Error::Solver` zurück, wenn das Modell unlösbar oder unbeschränkt ist; der
Text nennt dann `bound_cap` als Hilfe. Ein Modell braucht mindestens eine Reaktion mit
`objective != 0` (`set_objective`).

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

Validierung: FBA/FVA stimmen mit scipy/HiGHS an RECON1 und 40 Zufallsnetzwerken überein.

---

## 10. Sequenzen und Chemie

`seq::…` mit `bio` (rust-bio) und `bio_files`.

| Funktion | Beschreibung |
|---|---|
| `seq::formula_from_sdf(&str) -> Result<(String, f64)>` | Summenformel (Hill-Notation) und Masse (g/mol) aus einem SDF-Datensatz. Es zählen nur explizit angegebene Atome. |
| `seq::gc_content(&str) -> f32` | GC-Anteil 0…1. |
| `Pathway::attach_sdf(entity, sdf_text)` | Speichert Formel und Masse an der Entität. |
| `Pathway::attach_fasta(BufRead) -> Result<usize>` | Ordnet FASTA-Einträge zu und liefert die Anzahl der Entitäten mit neuer Sequenz. |
| `Pathway::write_fasta(Write) -> Result<usize>` | Schreibt alle Sequenzen (Kopfzeile: ID und Name); liefert die Anzahl. |

**Zuordnungsregeln für `attach_fasta`** – nur Entitäten der Arten `Gene`, `Rna`, `Protein`,
`Enzyme`, `Other` erhalten Sequenzen, und nur wenn sie noch keine haben. Ein Eintrag passt, wenn
seine ID genau gleich ist mit der Entitäts-ID, einem durch Leerzeichen getrennten Namensbestandteil
oder einer Xref (`id` oder `db:id`). Eine ID ohne Präfix (`10`) passt zusätzlich auf den lokalen Teil
eines präfixierten Namens (`hsa:10`); eine präfixierte ID (`hsa:10`) passt nie auf `mmu:10`.

```rust
use std::io::BufReader;

fn demo(p: &mut pathwaykit::Pathway) -> pathwaykit::Result<()> {
    let n = p.attach_fasta(BufReader::new(std::fs::File::open("genes.fasta")?))?;
    println!("{n} Sequenzen");
    p.attach_sdf("C00031", &std::fs::read_to_string("glucose.sdf")?)?;
    p.write_fasta(std::fs::File::create("out.fasta")?)?;
    Ok(())
}
```

---

## 11. XML-Baum

`xml::{Element, Node}` ist die interne Baumschicht auf `quick-xml`, öffentlich zugänglich, etwa
für eigene Formatmodule.

| Mitglied | Beschreibung |
|---|---|
| `Element { name, attrs, children }` | Qualifizierter Name, Attribute, Kinder (`Node::Element` / `Node::Text`) |
| `Element::parse(&str) -> Result<Element>` | Parst ein Dokument; iterativ, Tiefe höchstens 256. |
| `new`, `with_attr`, `with_text`, `with_child`, `set_attr`, `push` | Aufbau |
| `attr(key)` | Attribut nach vollem Namen, dann nach lokalem Namen (`rdf:ID` ≙ `ID`) |
| `child(local)`, `children_named(local)`, `elements()`, `descendants()` | Navigation nach lokalem Namen |
| `local_name()`, `text()` | lokaler Name, zusammengefasster Text |
| `to_xml_string()`, `to_document()` | Ausgabe ohne/mit XML-Deklaration (eingerückt) |

---

## 12. Rezepte

**KEGG-Pathway nach SBML und zurück prüfen**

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

**Genom-Skalenmodell (RECON1, BiGG-JSON oder SBML) analysieren**

```rust
use pathwaykit::{fba::{FbaOptions, fba}, read_file};
fn main() -> pathwaykit::Result<()> {
    let p = read_file("RECON1.xml")?;
    let opts = FbaOptions { bound_cap: Some(1e5), ..Default::default() };
    println!("{}", fba(&p, &opts)?.objective);
    Ok(())
}
```

**Medium ändern und Wachstum vergleichen**

```rust
use pathwaykit::{fba::{FbaOptions, fba}, Pathway};
fn demo(p: &Pathway) -> pathwaykit::Result<()> {
    let mut q = p.clone();
    q.set_bounds("EX_glc_e", Some(0.0), None)?;      // Glukose entfernen
    let (a, b) = (fba(p, &FbaOptions::default())?, fba(&q, &FbaOptions::default())?);
    println!("{} -> {}", a.objective, b.objective);
    Ok(())
}
```

**Zwei Modelle zusammenführen**

```rust
fn demo(a: &mut pathwaykit::Pathway, b: &pathwaykit::Pathway) -> pathwaykit::Result<()> {
    let mut b = b.clone();
    b.prefix_ids("b_");           // vermeidet versehentliche Vereinigung gleicher IDs
    a.merge(&b)?;
    a.validate()
}
```

**Kommandozeilenwerkzeuge** (Beispiele): `cargo run --release --example check datei.xml` liest
und validiert eine Datei und schreibt sie in alle Formate; `recon` und `recon_fba` laden RECON1;
`fuzz` prüft die Robustheit; `xcheck` exportiert Daten für die Gegenprüfung mit scipy.

---

## 13. Grenzen und häufige Fragen

**Warum fehlen mir nach der Konvertierung Relationen?** SBML, BioPAX und COBRA JSON kennen keine
KGML-Relationen. Sie bleiben im `Pathway`, werden aber nicht geschrieben.

**Warum ist die Stöchiometrie aus KGML immer 1?** KGML enthält keine Koeffizienten. Setzen Sie sie
mit `set_stoichiometry`, wenn Sie sie kennen.

**FBA meldet „infeasible“, obwohl das Modell lösbar ist.** Bei sehr großen Schranken
(±999999) kann der Simplex-Solver `microlp` fälschlich scheitern. Setzen Sie
`FbaOptions::bound_cap` (z. B. `Some(1e5)`).

**Wie groß dürfen Modelle sein?** Lesen und Schreiben sind für RECON1 (3741 Reaktionen) in unter
einer Sekunde möglich, FBA in etwa einer Sekunde. FVA und Knockout-Scans lösen je Reaktion bzw. Gen
ein LP und dauern bei genomweiten Modellen entsprechend. Nullraum und Erhaltungsrelationen sind
dichte Berechnungen für kleine bis mittlere Netze.

**Kann ich Turtle/N-Triples (BioPAX) lesen?** Nein, nur RDF/XML. Level 2 wird abgelehnt.

**Ist das GPML-Schreiben PathVisio-kompatibel?** Die Ausgabe folgt GPML 2013a und liest sich
wieder ein, wurde aber nicht gegen das XSD validiert oder in PathVisio geprüft.

**Thread-Sicherheit.** Alle Typen sind normale Datenstrukturen ohne globalen Zustand; `&Pathway` kann
von mehreren Threads gelesen werden.

**Lizenz.** MIT Lizenz
