# Task 3.1 – How Reactome builds its GO annotations

**In one sentence:** `go_lignees.tsv` takes every GO Biological Process annotation that
**Reactome** gives to a human protein, shows **which Reactome pathway it comes from and where
this pathway sits in the Reactome tree**, and tells whether **Reactome is the only source** of
this annotation in the full GO file.

| File | Content |
|---|---|
| `go_lignees.tsv` | One row per protein → GO term → Reactome event → parents → top-level pathway (3 244 rows) |
| `go_lignees_summary.png` | Summary figure of the table (see below) |
| `README.md` | This file |

Produced by `scripts/analyses/go_lignees.py` (table) and `scripts/analyses/figure_go_lignees.py`
(figure), from the local files in `data/` only (no internet, no API).

![Summary figure](go_lignees_summary.png)

- **A.** How Reactome makes a GO annotation: G6PI is in the pathway *Glycolysis* (depth 4 of
  the Reactome tree), which Reactome translates into the GO term *canonical glycolysis*. One
  decision, present in Reactome and in GO (§2, §6.1).
- **B.** Where the cited event sits in the Reactome tree: mostly depth 3 to 5 (82 % of the
  annotations citing a pathway); 238 annotations cite a reaction, which has no lineage in the
  local files (§8.1).
- **C.** Circularity: for 52 % of the (protein, GO term) pairs, Reactome is the only source in
  the full GO file (`goa_support = reactome_only`, §6.2).

---

## 1. Where the data come from

```
┌──────────────────────────────────────────────────────────────────────────────┐
│  THE ROWS come ONLY from Reactome                                             │
│  data/reactome/gene_association.reactome.gz  =  the GO annotations written   │
│  by Reactome, and nothing else  →  3 092 annotations                          │
└──────────────────────────────────────────────────────────────────────────────┘
                 │                                         │
                 ▼                                         ▼
  Reactome tree files                          Full GO file of human proteins (GOA)
  (where is the event in the tree?)            data/go/HUMAN-uniprot.gaf.gz
  → columns parent_1 … top_level_pathway       used ONLY as a check:
                                               "does anyone else give this annotation?"
                                               → column goa_support
```

- Every GO term in the table was assigned **by Reactome**. The task is about Reactome, so
  annotations made by other groups are **never** added as rows.
- The GOA file is used for **one column only**, `goa_support`: it checks each Reactome
  annotation against the annotations of all the other groups.

| File (in `data/`) | Used for |
|---|---|
| `reactome/gene_association.reactome.gz` | **The rows**: protein, GO term, cited Reactome event |
| `reactome/ReactomePathwaysRelation.txt` | The Reactome tree (`parent → child` links between pathways) |
| `reactome/ReactomePathways.txt` | Pathway names |
| `go/go-basic.obo` | GO term names |
| `go/HUMAN-uniprot.gaf.gz` | The check `goa_support` only |

Versions: Reactome v98, GO 2026-07-26 (see `outputs/1.3/00_versions.tsv`).

## 2. How Reactome makes a GO annotation

Reactome organises proteins into **pathways**, arranged as a tree. For each pathway, it
has chosen **one GO term**. When a protein is in a pathway, Reactome writes the annotation
"this protein → this GO term".

```
     REACTOME TREE                              GO

  Metabolism
      │
  Metabolism of carbohydrates
      │
  Glucose metabolism
      │
  Glycolysis  ═════ translated into ═════►  canonical glycolysis (GO:0061621)
      ▲
  G6PI (P06744) is in Glycolysis
      → Reactome writes:  G6PI → canonical glycolysis
```

In the Reactome GAF, this is one line:

```
P06744   G6PI_HUMAN   involved_in   GO:0061621   REACTOME:R-HSA-70171   TAS   …   Reactome
protein                             GO term      cited event            evidence   made by
```

Column 6 (`REACTOME:R-HSA-70171`) is the key: it says **which Reactome event the GO term
comes from**.

## 3. How the table is built, step by step

Follow the protein G6PI through the four steps.

**Step 1 – Read the Reactome GAF.** Keep the Biological Process annotations (aspect `P`)
of human proteins (taxon 9606), without `NOT`: **3 092 annotations**, for 2 057 proteins.

```
| protein | protein_entry | go_id      | event       |
| P06744  | G6PI_HUMAN    | GO:0061621 | R-HSA-70171 |
```

**Step 2 – Climb the Reactome tree.** `ReactomePathwaysRelation.txt` contains
`parent → child` lines. To find the parent of an event, look for it in the **child**
column, then do it again with the parent found, until there is no parent left:

```
search R-HSA-70171 as child → line "R-HSA-70326  R-HSA-70171"   → parent_1 = Glucose metabolism
search R-HSA-70326 as child → line "R-HSA-71387  R-HSA-70326"   → parent_2 = Metabolism of carbohydrates
search R-HSA-71387 as child → line "R-HSA-1430728  R-HSA-71387" → parent_3 = Metabolism
search R-HSA-1430728 as child → nothing: it is a top-level pathway, stop
```

In the script, each search is a join, repeated once per level:

```
| protein | go_id      | event       | parent_1    | parent_2    | parent_3      |
| P06744  | GO:0061621 | R-HSA-70171 | R-HSA-70326 | R-HSA-71387 | R-HSA-1430728 |
```

**Step 3 – Check the annotation in the full GO file (GOA).** Look for all lines of
`HUMAN-uniprot.gaf.gz` with this protein **and** this GO term, and read who made them
(column `assigned_by`). See §6.

**Step 4 – Add names.** Pathway names from `ReactomePathways.txt`, GO term names from
`go-basic.obo`.

```
Reactome GAF                    →  protein, GO term, event         3 092 annotations
     + ReactomePathwaysRelation →  parent_1 → … → top level        one join per level
     + GOA human GAF            →  is Reactome the only source?    goa_support
     + names                    →  readable table                  3 244 rows
```

## 4. How to read a row

A row is the Reactome tree laid on its side, starting from the protein:

```
  G6PI (P06744)                 ◄── protein             (starting point)
      │ receives
  canonical glycolysis          ◄── go_name             (written by Reactome)
      │ because it is in
  Glycolysis                    ◄── event_name          (depth 4)
      │ which is in
  Glucose metabolism            ◄── parent_1_name
      │ which is in
  Metabolism of carbohydrates   ◄── parent_2_name
      │ which is in
  Metabolism                    ◄── parent_3_name = top_level_pathway_name (depth 1)
```

| protein_entry | go_name | goa_support | event_name | parent_1_name | parent_2_name | parent_3_name | depth |
|---|---|---|---|---|---|---|---|
| G6PI_HUMAN | canonical glycolysis | also_other_sources | Glycolysis | Glucose metabolism | Metabolism of carbohydrates and carbohydrate derivatives | Metabolism | 4 |

## 5. Columns

| Column | Question it answers |
|---|---|
| `protein`, `protein_entry` | Which protein? (UniProt accession, UniProt entry name) |
| `go_id`, `go_name` | Which GO term did Reactome give it? |
| `goa_support` | In the full GO file, is Reactome the only source of this annotation? (§6) |
| `event`, `event_name` | Which Reactome event is cited as the origin of the GO term? |
| `event_type` | `pathway`, or `not_in_pathway_files` for events our files do not describe (§8.1) |
| `n_paths` | Through how many paths does the event reach the top of the tree? (§7.2) |
| `parent_1` … `parent_11` (+ `_name`) | The ancestors of the event, level by level |
| `depth` | Level of the event: 1 = top-level pathway |
| `top_level_pathway` (+ `_name`) | The top of the tree on this path (Metabolism, Immune System…) |

## 6. Circularity and the column `goa_support`

### 6.1 The problem

A Reactome GO annotation is **not a new piece of knowledge**: it is the Reactome pathway,
rewritten as a GO term. One decision ends up in two databases:

```
     one Reactome curator decides: "G6PI is in Glycolysis"
                         │
          ┌──────────────┴──────────────┐
          ▼                             ▼
   Reactome: pathway "Glycolysis"   GO: G6PI → "canonical glycolysis"
          │                             │
   Reactome enrichment              GO enrichment
          └──────────────┬──────────────┘
                         ▼
     "two databases agree"… but it is ONE source, counted twice
```

This is the **circularity** (direct derivation C1). It applies to **every row** of the table,
since all of them come from Reactome. The `parent_…` columns show that it also goes up the
tree: in Reactome, G6PI also belongs to Glucose metabolism, Metabolism of carbohydrates and
Metabolism.

### 6.2 How serious is it? Is Reactome alone?

The full GO file of human proteins (GOA, `HUMAN-uniprot.gaf.gz`) gathers the annotations of
**all** groups (UniProt, Ensembl, GO_Central, InterPro, Reactome…). Reactome's annotations
are imported into it unchanged, still marked `assigned_by = Reactome`. This is the file
usually used for a GO enrichment.

For each (protein, GO term) of the table, the script:
1. keeps all GOA lines with this protein **and** this GO term;
2. reads who made them (`assigned_by`);
3. writes the verdict in `goa_support`.

```
IKBKB + GO:0002755 (MyD88-dependent toll-like receptor signaling pathway)
   GOA lines:  IKBKB  GO:0002755  TAS  Reactome          ← only one line
   → reactome_only: GO knows this only because Reactome said it

G6PI + GO:0006094 (gluconeogenesis)
   GOA lines:  GPI  GO:0006094  TAS  Reactome
               GPI  GO:0006094  IBA  GO_Central
               GPI  GO:0006094  IEA  Ensembl
               GPI  GO:0006094  IEA  InterPro
   → also_other_sources: three other groups give it too
```

| `goa_support` | Meaning | (protein, GO term) pairs |
|---|---|---|
| `reactome_only` | Only Reactome gives it: the GO annotation is a **pure copy** of Reactome | 1 492 (52 %) |
| `also_other_sources` | Other groups give it too: Reactome's line is still a copy, but there is other support | 1 321 (46 %) |
| `not_in_goa` | Not in the GOA file at all (the GOA file is older than Reactome v98) | 48 (2 %) |

**Careful:** the evidence code `TAS` does **not** tell the source. TAS (*Traceable Author
Statement*) says **what** the annotation relies on (a statement in the literature);
`assigned_by` says **who** made it. Reactome uses TAS everywhere, but other groups can too.

**Limits of the check:** only the **exact** GO term is compared (another group annotating a
more specific term is not counted), and whether the other groups are truly independent of
Reactome is not checked.

## 7. Why values repeat

There are 3 092 annotations but 3 244 rows, and the same protein, GO term or event appears
on several rows. Four reasons:

### 7.1 A protein has several annotations
A protein can be in several Reactome events. G6PI has 2 (glycolysis, gluconeogenesis);
AKT1 (P31749) has 22. 524 of the 2 057 proteins have more than one annotation.

### 7.2 An event has several parents → one row per path (+152 rows)
A pathway can be filed under several parents. The annotation is then written **once per
path to the top**, and `n_paths` says how many. Example, GNAI1 (P63096):

```
Signal Transduction                          Neuronal System
  └ … └ G-protein mediated events              └ … └ Activation of GABAB receptors
              └───────────────┬────────────────────┘
                Adenylate cyclase inhibitory pathway
                              ║
   adenylate cyclase-inhibiting G protein-coupled receptor signaling pathway
                              ▲
                        GNAI1 (P63096)
```

| protein_entry | event_name | n_paths | parent_1_name | top_level_pathway_name |
|---|---|---|---|---|
| GNAI1_HUMAN | Adenylate cyclase inhibitory pathway | 2 | G-protein mediated events | Signal Transduction |
| GNAI1_HUMAN | Adenylate cyclase inhibitory pathway | 2 | Activation of GABAB receptors | Neuronal System |

**One annotation seen through two paths**, not two annotations. 65 annotations are in this
case, up to 10 paths (*MAP kinase activation*, R-HSA-450294).

### 7.3 Several events give the same GO term
Each event gives **one** GO term, but several events can give the **same** term:
*xenobiotic metabolic process* comes from 19 events (Acetylation, Conjugation of benzoate
with glycine…). 122 of the 560 GO terms come from several events: GO loses part of
Reactome's detail.

### 7.4 The same (protein, GO term) cited by several events (+231 annotations)
172 pairs are cited by more than one event. Example: IKBKB receives *MyD88-dependent
toll-like receptor signaling pathway* through *MyD88:MAL(TIRAP) cascade initiated on plasma
membrane* and through *MyD88 cascade initiated on plasma membrane*. It looks like two
supports, but it is the same Reactome curation.

```
2 861 (protein, GO term) pairs
+ 231  pair cited by several events     → 3 092 annotations (protein, GO term, event)
+ 152  event with several paths          → 3 244 rows
```

To count annotations, deduplicate on (`protein`, `go_id`, `event`); to count pairs, on
(`protein`, `go_id`).

## 8. Special cases

### 8.1 `not_in_pathway_files`: reactions
Reactome also cites **reactions** (single biochemical steps inside a pathway), not only
pathways. Our two Reactome tree files describe **pathways only**, so for these events we
have no name and no parent: the row is empty after `n_paths`. 193 events, **238 annotations
(8 %)**. Example: R-HSA-8865774 (*protein polyglutamylation*, 6 proteins). Its position in
Reactome can be seen on reactome.org, but not in any local file. With local files only we
know these events are **not** pathways, hence the cautious label.

### 8.2 One chicken pathway
LIG4 (P49917), a human protein, is annotated *double-strand break repair via nonhomologous
end joining* through a **chicken** pathway (R-GGA-353423). Its lineage is the chicken tree.
It is the only such case.

## 9. Key numbers

| | Value |
|---|---|
| Reactome GO BP annotations of human proteins | 3 092 |
| Proteins / (protein, GO term) pairs | 2 057 / 2 861 |
| Cited events | 824 (631 pathways, 193 `not_in_pathway_files`) |
| Distinct GO terms / reached by several events | 560 / 122 |
| Rows of the table | 3 244 |
| Cited pathways at depth 3 to 5 (shortest path) | 82 % (median depth 4) |
| Cited top-level pathways (depth 1) | 5 |
| Top-level pathway with the most cited events | Metabolism (213), then Immune System (70) |
| Most used event | *RHO GTPase cycle* → *regulation of small GTPase mediated signal transduction*, 103 proteins |
| Pairs given only by Reactome in GOA (`reactome_only`) | 1 492 / 2 861 (52 %) |

## 10. What to remember

1. **Reactome translates its pathways into GO terms.** Each event always gives the same
   single GO term (*Glycolysis* → *canonical glycolysis*).
2. **It annotates at a fine level**: mostly pathways at depth 3 to 5, rarely a whole
   top-level pathway.
3. **These GO annotations are copies of Reactome.** A GO enrichment and a Reactome
   enrichment on the same genes count the same curation twice: circularity.
4. **For about half of them, Reactome is the only source** (`reactome_only`): in the GO file
   used for enrichment, these annotations exist only because Reactome wrote them.

## 11. Limitations

- **Reactions have no lineage** (§8.1): 8 % of the annotations.
- **`goa_support` compares the exact GO term only**, and does not check whether the other
  groups are independent of Reactome.
- **Rows are paths, not annotations** (§7.4): deduplicate before counting.

## 12. Regenerate the table

```
python scripts/analyses/go_lignees.py
python scripts/analyses/figure_go_lignees.py
```

The first script reads file paths from `outputs/1.3/config.py` and writes
`outputs/3.1/go_lignees.tsv`; the second reads this table and writes
`outputs/3.1/go_lignees_summary.png`.

## 13. Glossary

| Term | Meaning |
|---|---|
| GAF | Gene Association File: one GO annotation per line (protein, GO term, evidence, who made it…) |
| Reactome GAF | The GO annotations written by Reactome only (`gene_association.reactome.gz`) |
| GOA human GAF | All GO annotations of human proteins, from every group (`HUMAN-uniprot.gaf.gz`) |
| `assigned_by` | Column of a GAF saying **who** made the annotation |
| Evidence code (TAS, IEA, IDA…) | Says **what** the annotation relies on, not who made it |
| Annotation | One line of the Reactome GAF: a protein, a GO term and the Reactome event it comes from |
| Event | Anything Reactome can cite: a pathway or a reaction |
| Top-level pathway | A pathway with no parent (Metabolism, Immune System…), depth 1 |
| Lineage | The chain of parents from an event up to a top-level pathway |
| Circularity | One piece of information counted as two independent ones |
