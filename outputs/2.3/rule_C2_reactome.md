# C2 rule – Shared basis (Reactome)

Version v0 – 2026-12-16 (exploratory draft: the project description documents no C2 mechanism for Reactome; to be tested in the pilot and validated before it is frozen)

## 1. Definition

A GO annotation is **C2 for a pathway database B** when the annotation and the membership of the protein in a pathway of B **rest on the same underlying structure**, without one being produced from the other (project description, Table 2). C2 is judged on the structure, not on the references (that is C3), and C1 is applied first: a pair that has a C1 line is never classified C2.

For Reactome, the links described in the project description (GAF provided by Reactome, GO-CAM conversion) are direct derivations, so C1. The only structure that Reactome and GO annotations can share, with the files available, is the **relation between proteins of different species**:

- Reactome infers the pathways and reactions of other species from the human ones. The inferred identifiers keep the same number (`R-HSA-123` → `R-MMU-123`). On the mapping files used here, every pathway number of the mouse is found among the human pathways.
- An IBA annotation of a human protein P is propagated from experimental annotations of proteins M of the same family, which the With/From field cites.

If M, in another species, sits in the Reactome pathway that has the same number as a pathway of P, then Reactome and the IBA annotation both rest on the relation between P and M. This is the proposed C2 mechanism. It is **not established**: that Reactome's orthology and the PANTHER families describe the same relation is an assumption, to be checked in the pilot.

## 2. Criteria

| Criterion      | What is read                                                                                                  | Question                                                                       |
| -------------- | ------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------ |
| Evidence       | GOA column 7 is `IBA` and column 15 `assigned_by` is `GO_Central`                                            | Was the annotation propagated from family members?                             |
| Cited proteins | GOA column 8 `With/From`: tokens `UniProtKB:<accession>` other than P (separators `\|` or `,`)              | Which family members support the annotation?                                   |
| Pathways of P  | `UniProt2Reactome.txt` (lowest-level pathways), human lines                                                   | In which specific pathways is P?                                               |
| Pathways of M  | `UniProt2Reactome.txt`, lines of other species, compared by identifier number                               | Is M in the inferred pathway that has the same number?                         |
| Reactions      | `UniProt2ReactomeReactions`, same comparison by number                                                         | Do P and M also share a reaction?                                              |

Only the `UniProtKB:` tokens can be used: the other identifiers of the With/From field (MGI, RGD, FB, ZFIN, SGD, WB…) are not in the Reactome files. The pathways are compared at the **lowest level** (`UniProt2Reactome.txt`), because at upper levels (for example « Metabolism ») any ortholog of any protein of the pathway would match. `UniProt2Reactome_All_Levels` (all pathways, ancestors included) is used to count the pathways of the protein and to detect matches that exist only at upper levels (column `upper_level_match_only`, not counted as C2).

## 3. From lines to pairs

A **pair** is a protein and a GO term (columns 2 and 5). Each IBA line gets a level, then each pair gets the best level of its lines:

| C2 level      | Condition                                                                                                                                   |
| ------------- | ------------------------------------------------------------------------------------------------------------------------------------------- |
| strong        | a cited protein M of another species is in the lowest-level pathway that has the same number as a pathway X of P, **and** M shares at least one reaction number with P |
| weak          | same, without a shared reaction                                                                                                              |
| non_c2        | P has lowest-level pathways, at least one cited protein is known to Reactome, and no cited protein matches                                   |
| not_evaluable | P has no Reactome pathway, or no cited protein is known to Reactome                                                                           |
| no_iba_line   | the pair has no IBA annotation: the rule does not apply                                                                                       |

`not_evaluable` is not C0: independence cannot be claimed for a pair that cannot be tested.

The pair status (for removing C2 annotations) is `C2_exclusive` if all its lines are flagged strong or weak, `C2_shared` if only some are (another source remains), and `non_C2` otherwise.

Two limits of the level: the shared reaction is **not** checked to belong to pathway X (the mapping files do not link reactions to pathways), and the cited protein M is not checked to be the one from which Reactome inferred its pathway. The manual check covers both.

## 4. Lines considered

The same GAF lines as for the other rules: biological processes only (column 9 = `P`), human only (column 13 contains `taxon:9606`), UniProt proteins only (column 1 = `UniProtKB`), without negative annotations (column 4 contains `NOT`). UniProt identifiers are compared after removing any isoform suffix.

## 5. Points to settle in the pilot

- **Is the mechanism real?** For each pair, check on the Reactome pages that the event of the other species is inferred from the human event, and in QuickGO that M is the experimental source of the IBA. If the sampled pairs do not show a common basis, C2 is declared « not applicable for Reactome » (pre-registration section 4). A threshold of 7 pairs out of 10 per stratum has been proposed for the exploratory check; it has to be validated.
- **Human paralogs.** A human protein M of the same family that sits in the same pathway as P is recorded (`human_member_same_pathway`) but is **not** counted as C2: it is co-membership in a pathway, not a shared basis. On the 50 pilot pairs this flag is `yes` for 8 of the 10 negative controls, so it does not separate the strata.
- **Definition of a pair with a pathway.** The semantic proximity between a GO term and a pathway is not fixed yet. In the pilot, one qualifying lowest-level pathway of the protein is drawn at random for each pair, without semantic filter. Propagation to ancestor terms is not applied.
- **Versions.** The GAF provided by Reactome is Version 98 (generated 2026-10-19). The mapping files are not labelled, and the archive of `UniProt2Reactome_All_Levels` is dated 2026-12-03. 97 to 98 % of the (protein, reaction) pairs of the GAF are found in the reactions file, which may or may not reflect a version difference. The release of the mapping files has to be confirmed.
- **Small strata.** Only 49 pairs are `weak`, so the weak stratum of the pilot takes 20 of 49.

## 6. Other databases

PANTHER is covered by `rule_C2.md`. PathBank: no criterion until a verifiable common mechanism is found.

## History

| Version | Date       | Change                                                              |
| ------- | ---------- | ------------------------------------------------------------------- |
| v0      | 2026-12-16 | Exploratory Reactome rule based on the orthology inference of Reactome |
