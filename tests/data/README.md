# Test data

The integration tests read these files from this directory (`tests/data_present.rs` checks that all exist):

| Files | Content |
|---|---|
| `hsa00010.xml`, `ko00010.xml`, `ec00010.xml`, `rn00010.xml`, `hsm00300.xml`, `ctc03020.xml`, `ko00563.xml`, `ec00980.xml`, `ko05219.xml`, `rn00965.xml` | KGML files from KEGG (with `DOCTYPE`) |
| `kegg_compound.txt`, `kegg_glycan.txt`, `kegg_reaction.txt`, `kegg_enzyme.txt` | KEGG flat files for name resolution |
| `WP543_ketone_bodies.gpml` | GPML from WikiPathways |
| `e_coli_core.json.gz`, `.xml.gz`, `.mat`, `.mat.gz` | BiGG e_coli_core model in COBRA JSON, SBML and MAT |
| `metatool_example.dat` | Metatool input file |

If a clone or source archive lacks them, copy them from the project's full distribution; without them the tests fail.
