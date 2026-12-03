# Analyse exploratoire du tableau 2D (GO BP humain x pathways)

Généré par `scripts/eda_2d.py` à partir de `data/processed/`. Statut : **exploratoire (phase pilote)**, à déclarer dans la section 1.3 du pré-enregistrement. Population par défaut : lignes BP du GAF GOA humain, sans les annotations NOT.


## 1. Dimensions

Lignes de GAF (taxon:9606) par fichier et par aspect. Lignes BP du GAF Reactome déjà présentes dans GOA (même gène, terme, référence ; assigned_by=Reactome) : 3,031/3,092 = 98.0% (IC95 Wilson 97.5%–98.5%).

| source_file | aspect | n_lines | n_negated | n_gene_products | n_go_terms | n_assigned_by | n_evidence_codes |
|---|---|---|---|---|---|---|---|
| goa_human | C | 282,721 | 253 | 32,393 | 1,949 | 33 | 20 |
| goa_human | F | 422,156 | 631 | 27,098 | 4,880 | 37 | 18 |
| goa_human | P | 205,599 | 613 | 31,621 | 11,200 | 35 | 20 |
| reactome_gaf | C | 89,444 | 0 | 9,321 | 106 | 1 | 1 |
| reactome_gaf | F | 4,750 | 0 | 2,256 | 961 | 1 | 2 |
| reactome_gaf | P | 3,092 | 0 | 2,057 | 560 | 1 | 1 |

Produits de gènes présents dans GOA, par type :

| db_object_type | n_gene_products |
|---|---|
| protein | 19,776 |
| antisense_lncRNA | 4,114 |
| rRNA | 4,080 |
| lncRNA | 3,445 |
| miRNA | 3,201 |
| protein_complex | 2,274 |
| tRNA | 838 |
| ncRNA | 678 |
| SRP_RNA | 214 |
| snoRNA | 174 |
| lincRNA | 71 |
| snRNA | 20 |
| enzymatic_RNA | 13 |
| piRNA | 4 |


## 2. Nombre d'associations BP par protéine

17,598 protéines UniProtKB ont au moins une annotation BP positive ; 2,178 protéines de GOA n'en ont aucune (MF/CC seulement). Médiane 6 annotations (4 termes distincts), maximum 310.

| measure | count | mean | std | min | 10% | 25% | 50% | 75% | 90% | 99% | max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| n_annotations | 1.76e+04 | 10.43 | 14.51 | 1 | 1 | 3 | 6 | 12 | 23 | 69 | 310 |
| n_terms | 1.76e+04 | 6.968 | 9.113 | 1 | 1 | 2 | 4 | 8 | 15 | 45 | 167 |

![02_bp_annotations_per_protein](figures/02_bp_annotations_per_protein.png)

Concentration : les 10 % de protéines les plus annotées portent 41.5% des annotations BP.


## 3. Le GOA BP décrit par type de preuve

Codes de preuve GO regroupés selon la documentation GO (config/pipeline.yaml). IC95 de Wilson sur chaque proportion. n_gene_products compte tous les produits (protéines, ARN, complexes).

| evidence_group | n_annotations | n_gene_products | pct_with_pmid | share |
|---|---|---|---|---|
| experimental | 66,949 | 11,687 | 1 | 0.3266 |
| high_throughput | 279 | 237 | 1 | 0.001361 |
| phylogenetic | 26,241 | 14,420 | 0 | 0.128 |
| computational | 19,950 | 4,882 | 0.07434 | 0.09732 |
| author_statement | 25,439 | 10,024 | 0.8804 | 0.1241 |
| curator_statement | 966 | 687 | 0.8841 | 0.004713 |
| electronic | 65,162 | 24,738 | 0 | 0.3179 |

![03_bp_evidence_codes](figures/03_bp_evidence_codes.png)


## 4. Proportion d'origine (assigned_by)

Ressource productrice de chaque annotation BP, croisée avec le groupe de preuve. Les 12 premières ressources sont montrées, le reste est regroupé dans « Autres ».

| assigned_by | total | share_of_bp |
|---|---|---|
| UniProt | 69,365 | 0.3384 |
| GO_Central | 26,754 | 0.1305 |
| Ensembl | 26,389 | 0.1287 |
| BHF-UCL | 18,177 | 0.08867 |
| ComplexPortal | 13,736 | 0.06701 |
| InterPro | 11,174 | 0.05451 |
| RNAcentral | 11,111 | 0.0542 |
| Autres | 6,577 | 0.03209 |
| ARUK-UCL | 6,287 | 0.03067 |
| PINC | 5,264 | 0.02568 |
| GOC | 4,720 | 0.02303 |
| Reactome | 3,037 | 0.01482 |
| MGI | 2,395 | 0.01168 |

![04_bp_assigned_by_x_evidence_group](figures/04_bp_assigned_by_x_evidence_group.png)


## 5. Références bibliographiques

Part des annotations qui citent au moins un PMID (les autres citent un GO_REF de pipeline ou un identifiant Reactome) : c'est le champ utilisé pour la catégorie C3.

| evidence_group | n | mean_n_references | share_with_pmid |
|---|---|---|---|
| experimental | 66,949 | 1 | 1 |
| high_throughput | 279 | 1 | 1 |
| phylogenetic | 26,241 | 1 | 0 |
| computational | 19,950 | 1 | 0.07434 |
| author_statement | 25,439 | 1 | 0.8804 |
| curator_statement | 966 | 1 | 0.8841 |
| electronic | 65,162 | 1 | 0 |


## 6. Spécificité des termes annotés

Profondeur du terme (plus long chemin is_a/part_of jusqu'à la racine BP). Médianes par groupe : experimental 8, high_throughput 8, phylogenetic 7, computational 7, author_statement 7, curator_statement 8, electronic 7.

![06_bp_term_depth_by_evidence_group](figures/06_bp_term_depth_by_evidence_group.png)


## 7. Branches de premier niveau de BP

Une annotation compte dans chaque branche de premier niveau qu'elle atteint par propagation (les branches se recouvrent, la somme dépasse 100 %). C'est la raison d'être de la vue 3D : ce champ est multivalué en 2D.

| level1_branch | n_annotations | share_of_bp_annotations |
|---|---|---|
| cellular process | 101,081 | 0.4931 |
| biological regulation | 92,002 | 0.4488 |
| response to stimulus | 36,126 | 0.1762 |
| localization | 19,544 | 0.09534 |
| multicellular organismal process | 18,626 | 0.09086 |
| developmental process | 16,991 | 0.08289 |
| immune system process | 6,610 | 0.03225 |
| biological process involved in interspecies interaction between organisms | 4,272 | 0.02084 |
| homeostatic process | 2,986 | 0.01457 |
| reproductive process | 2,979 | 0.01453 |
| locomotion | 653 | 0.003186 |
| viral process | 449 | 0.00219 |
| rhythmic process | 350 | 0.001707 |
| growth | 334 | 0.001629 |
| detoxification | 268 | 0.001307 |
| pigmentation | 206 | 0.001005 |
| biological process involved in intraspecies interaction between organisms | 78 | 0.0003805 |

![07_bp_level1_branches](figures/07_bp_level1_branches.png)


## 8. Couverture des protéines par ressource

Univers : 20,721 accessions UniProtKB vues dans au moins une source. PathBank n'est pas encore téléchargé : sa colonne est vide.

| resource | n_proteins |
|---|---|
| GO BP | 17,599 |
| Reactome | 11,958 |
| PANTHER famille | 19,450 |
| PANTHER pathway | 2,580 |
| GO-CAM | 2,851 |
| PathBank | 0 |

Combinaisons les plus fréquentes (lecture type UpSet) :

| combination | n_proteins |
|---|---|
| GO BP + Reactome + PANTHER famille | 7,259 |
| GO BP + PANTHER famille | 5,557 |
| PANTHER famille | 1,878 |
| GO BP + Reactome + PANTHER famille + GO-CAM | 1,623 |
| GO BP + Reactome + PANTHER famille + PANTHER pathway | 1,378 |
| GO BP + Reactome + PANTHER famille + PANTHER pathway + GO-CAM | 800 |
| Reactome | 493 |
| (aucune : MF/CC seulement) | 351 |
| GO BP + PANTHER famille + PANTHER pathway | 344 |
| GO BP + PANTHER famille + GO-CAM | 282 |
| Reactome + PANTHER famille | 265 |
| GO BP | 218 |

![08_protein_resource_combinations](figures/08_protein_resource_combinations.png)


## 9. Taille des pathways

Nombre de protéines par pathway (Reactome : propagé à tous les niveaux de la hiérarchie).

| resource | count | mean | std | min | 25% | 50% | 75% | 90% | max |
|---|---|---|---|---|---|---|---|---|---|
| PANTHER | 159 | 39.16 | 52.12 | 1 | 4.5 | 21 | 49.5 | 101.2 | 306 |
| Reactome | 2,889 | 49.49 | 146.3 | 0 | 5 | 15 | 44 | 103 | 2,580 |

![09_pathway_sizes](figures/09_pathway_sizes.png)


## 10. Indicateurs bruts de dépendance (exploratoires)

Sur 204,986 annotations BP positives de GOA. Ces drapeaux ne sont PAS la classification C0–C3 : ils indiquent quels champs portent l'information et dans quel ordre de grandeur. Une annotation peut cumuler plusieurs drapeaux. Les règles définitives seront figées au pré-enregistrement.

| indicator | n_annotations | share | ci95_low | ci95_high |
|---|---|---|---|---|
| assigned_by = Reactome | 3,037 | 0.01482 | 0.0143 | 0.01535 |
| Reactome : gène membre du pathway cité en référence | 2,801 | 0.01366 | 0.01317 | 0.01418 |
| (gène, terme) présent dans un GO-CAM importé de Reactome | 1,572 | 0.007669 | 0.0073 | 0.008056 |
| (gène, terme) présent dans un GO-CAM (tout modèle) | 10,207 | 0.04979 | 0.04886 | 0.05074 |
| IBA avec nœud PANTHER (PTN) en With/From | 26,241 | 0.128 | 0.1266 | 0.1295 |
| IBA et gène membre d'un pathway PANTHER | 5,534 | 0.027 | 0.0263 | 0.02771 |
| Gène membre d'au moins un pathway Reactome | 149,402 | 0.7288 | 0.7269 | 0.7308 |


## 11. Date des annotations

Colonne 14 du GAF : date de la dernière vérification ou modification de la ligne, pas sa date de création : elle ne date pas l'origine de la preuve.

![11_bp_annotation_date_by_group](figures/11_bp_annotation_date_by_group.png)
