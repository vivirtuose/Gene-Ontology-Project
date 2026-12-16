# Task 3.4 – Concentration of pairs and PANTHER families

## Question

Are Reactome-derived GO annotations concentrated on a few proteins, like the annotations of the whole GOA, and which PANTHER families do these proteins belong to?

## Findings

1. Reactome-derived pairs are less concentrated than those of the whole GOA: the 10 % most annotated proteins carry 26 % of Reactome pairs, against 40 % of GOA pairs (Gini 0.24 against 0.52; median 1 Reactome pair per protein, maximum 13 for SRC).
2. Reactome pairs are spread over 997 PANTHER families, and the 10 largest families carry only 11 % of them.
3. The over-represented families are mostly enzymes and transporters (kinases, cytochromes P450, adenylate cyclases, ABC and SLC transporters), so Reactome circularity should affect metabolism and transport terms rather than a few highly studied proteins.

## Files

| File | Content |
|---|---|
| `13_concentration_families.py` | Script producing all the files below |
| `tables/13_concentration.tsv` | Concentration curves: for each share of proteins (0–100 %, most annotated first), the cumulative share of GOA pairs and of Reactome pairs |
| `tables/13_families.tsv` | All PANTHER families with Reactome pairs, ranked; for each, its share of Reactome pairs, its share of GOA pairs and their ratio. Proteins without a PANTHER family are counted in the last row (`no_family`) |
| `tables/13_summary.tsv` | Key figures for GOA and Reactome: number of proteins and pairs, share carried by the top 10 %, median, maximum, Gini coefficient, number of families |
| `figures/13_concentration.png` | Left: concentration curves. Right: top 10 families, share of Reactome pairs against share of GOA pairs |

## Definitions

- **Pair**: a (protein, GO term) couple, counted once whatever the number of GAF lines.
- **Reactome pair**: a pair with at least one C1 line (task 2.2 rule: `assigned_by` = Reactome, otherwise a reference starting with `Reactome:`).
- **Scope**: human UniProtKB GO BP annotations, without `NOT` (same as task 2.2).
- **PANTHER family**: identifier from column 4 of `PTHR19.0_human.txt`, without the subfamily (`:SF…`).

## Running the script

```bash
python 13_concentration_families.py --gaf HUMAN-uniprot.gaf.gz \
    --panther PTHR19.0_human.txt --outdir .
```

Requires Python 3 and matplotlib.

## Data

| File | md5 |
|---|---|
| `HUMAN-uniprot.gaf.gz` (2026-07-28) | `f74b40c53bdf8ed39d300a491eaf852d` |
| `PTHR19.0_human.txt` | `3f24be1cfe60e70f7046f06e0cb2bdb4` |
