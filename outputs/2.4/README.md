# C3 rule – Shared reference

Version v0 – 2026-12-16

## 1. Definition

A GO annotation is **C3 for a pathway database B** when it cites **at least one publication that B also cites for the same protein**. In that case, the GO annotation and the membership of the protein in a pathway of B may rest on the same evidence.

C3 does not mean that one was derived from the other (that is C1). It does not say that the publication supports both statements in the same way, nor that the annotation is biologically correct.

This version covers **Reactome** only.

## 2. Criteria

A publication is identified by its PubMed identifier (PMID).

| Side | What is read |
| --- | --- |
| GO annotation | GAF column 6 `DB:Reference`, values `PMID:` (several possible, separated by `\|`) |
| Protein in Reactome | `UniProt2Reactome*` files (protein to reaction or pathway) |
| Reactome references | `ReactionPMIDS.txt` (Reactome identifier to PMID) |

`GO_REF` and `Reactome:` values are not publications and are ignored. Isoform accessions (`P12345-2`) are mapped to the canonical accession.

The shared PMID is searched at three levels:

| Level | Where | Role |
| --- | --- | --- |
| N1 | reactions in which the protein participates | **main rule** |
| N2 | lowest-level pathways of the protein | sensitivity analysis |
| N3 | pathways above them in the hierarchy | sensitivity analysis |

N2 and N3 are evaluated only if pathway references are available in the input files. If not, they are reported as **not tested**, not as absent.

## 3. From lines to pairs

Each line is compared with Reactome, then each (protein, GO term) pair is classified from level N1:

| Pair status | Condition |
| --- | --- |
| C3_exclusive | all its lines share a PMID |
| C3_shared | only some of its lines share a PMID |
| non_C3 | at least one line has a PMID, but none is shared |
| not_evaluable | none of its lines has a PMID |

A `not_evaluable` pair is not proof of independence: it cannot be tested by this rule.

## 4. Lines considered

Same GAF lines as for C1:

- biological processes only (column 9 = `P`);
- human only (column 13 contains `taxon:9606`);
- UniProt proteins only (column 1 = `UniProtKB`);
- without negative annotations (column 4 contains `NOT`).

## 5. Relation with C1

C3 is computed for every pair, independently of C1. In the final typology, C1 takes priority over C3 (to be validated). Pairs with at least one C1 line are excluded from the C3 pilot.

## 6. High-throughput publications

A publication cited for very many proteins is weaker evidence of a shared source. The distribution of proteins per PMID is examined first; a threshold may then be set **before** v1, and results are reported with and without it.

Threshold: not yet set.

With a threshold, a pair whose PMIDs are all above it is currently counted as `non_C3`.

## 7. Pilot

Fixed seed 20261215, pairs sampled among non-C1 pairs:

| Stratum | Content | Planned |
| --- | --- | --- |
| S1 | shared PMID at N1 | 20 |
| S2 | shared PMID at N2 or N3 only | 20 |
| S3 | no shared PMID, references on both sides | 10 |

If N2 and N3 are not tested, S2 is empty and 30 pairs are sampled.

## 8. Script and output

`10_pilot_rule_c3.py` applies the rule:

1. reads the GAF (section 4) and extracts the PMIDs and C1 lines;
2. reads the Reactome files and prints how many reactions and pathways have a PMID;
3. compares the PMIDs of each line with those of the same protein at N1, N2 and N3;
4. gives each pair a status (section 3) and prints the totals (C1 pairs included);
5. samples the pilot pairs (section 7).

```
python 10_pilot_rule_c3.py --gaf HUMAN-uniprot.gaf.gz \
    --reactions UniProt2ReactomeReactions.txt --lowest UniProt2Reactome.txt \
    --all-levels UniProt2Reactome_All_Levels.txt --pmids ReactionPMIDS.txt \
    --obo go-basic.obo --output 10_pilot_50_pairs_C3.tsv
```

The output has one row per sampled pair:

| Column | Content |
| --- | --- |
| `pair_id`, `stratum` | pair number and stratum (S1, S2, S3) |
| `uniprot_id`, `symbol`, `go_id`, `go_name` | protein and GO term |
| `n_lines` | number of GAF lines of the pair |
| `pair_status_rule` | status given by the rule (N1) |
| `evidence_codes`, `assigned_by` | evidence codes and sources |
| `goa_pmids` | PMIDs cited by the pair |
| `max_proteins_per_pmid` | number of proteins for its most widely cited PMID |
| `C3_N1`, `C3_N2`, `C3_N3` | 1 = shared PMID at this level, 0 = none found (or not tested) |
| `shared_pmids_N*`, `reactome_objects_N*` | shared PMIDs and the Reactome objects citing them |
| `pubmed_urls` | links to the shared PMIDs |
| `manual_verdict`, `manual_reason` | filled in by hand |

## History

| Version | Date | Change |
| --- | --- | --- |
| v0 | 2026-12-16 | Definition, criteria, levels, line and pair classification, pilot |
