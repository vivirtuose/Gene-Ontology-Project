# C1 rule – Direct derivation

Version v0 – 2026-12-15

## 1. Definition

A **GO annotation** is a line of the GAF file that links a protein to a GO term, together with its source (who wrote it, from which reference, with which evidence code).

A GO annotation is **C1 for a pathway database B** when it was **produced by B, or from the data of B**. In that case, the GO annotation and the membership of the protein in a pathway of B are not two independent pieces of evidence: they are the same information present in two resources (project description, Table 2).

C1 describes where the annotation comes from. It does not say whether the annotation is biologically correct.

## 2. Criteria

Depending on the database, an annotation can be recognised as C1 by one of these criteria:

| Criterion  | What is read in the GAF                                                     | Question                                                       |
| ---------- | --------------------------------------------------------------------------- | -------------------------------------------------------------- |
| Producer   | column 15 `assigned_by`                                                   | Was the annotation written by B?                               |
| Reference  | column 6 `DB:Reference` (several references possible, separated by `\|`) | Does the annotation cite B as its source?                      |
| Conversion | external files (for example GO-CAM models)                                  | Was the annotation generated automatically from the data of B? |

For each database, the criteria that apply, their exact values and the order in which they are applied are specified separately.

## 3. From lines to pairs

A **pair** is a protein and a GO term (columns 2 and 5). The same pair can appear on several lines of the GAF, one per source.

Each line is classified first (C1 or non C1), then each pair:

| Pair status  | Condition                                                               |
| ------------ | ----------------------------------------------------------------------- |
| C1_exclusive | all its lines are C1: the database is the only source of the annotation |
| C1_shared    | only some of its lines are C1: there is at least one other source       |
| non_C1       | none of its lines is C1                                                 |

This distinction matters when C1 annotations are removed: a C1_shared pair remains annotated thanks to its other sources, whereas a C1_exclusive pair disappears.

## 4. Lines considered

For all databases, the same GAF lines are kept:

- biological processes only (column 9 = `P`);
- human only (column 13 contains `taxon:9606`);
- UniProt proteins only (column 1 = `UniProtKB`);
- without negative annotations (column 4 contains `NOT`).

C2 (shared basis) and C3 (shared reference) are defined by other rules.

## History

| Version | Date       | Change                                             |
| ------- | ---------- | -------------------------------------------------- |
| v0      | 2026-12-15 | Definition, criteria, line and pair classification |
