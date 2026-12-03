# Préparation des données : sources, tableau 2D, graphe 3D, requêtes

Ce document décrit ce qui a été préparé, comment le reproduire et comment
l'interroger. Le compte rendu du sujet est dans `doc/compte_rendu_sujet.md`.

## 1. Inventaire des données (état au 2026-12-03)

Versions, tailles, md5 et SHA-256 de chaque fichier : `data/MANIFEST.tsv`
(régénéré par `scripts/download_data.py --manifest-only`). URL et dates
d'accès : `config/data_sources.yaml`.

| Source demandée | Fichier(s) | Version | Statut |
|---|---|---|---|
| GOA humain (GAF) | `data/HUMAN-uniprot.gaf.gz` | GAF 2.2, UniProt, 2026-07-28 19:42 | présent (accès 2026-11-20) |
| Ontologie GO | `data/go-basic.obo` | releases/2026-07-26 | présent (accès 2026-11-20) |
| GAF Reactome | `data/gene_association.reactome.gz` | GAF 2.2, Reactome V98, 2026-10-19 | présent (accès 2026-11-20) |
| Reactome : pathways | `data/ReactomePathways.txt` | V98 | présent (accès 2026-11-20) |
| Reactome : hiérarchie | `data/reactome/ReactomePathwaysRelation.txt` | V98 | **téléchargé le 2026-12-03** |
| Reactome : correspondances | `data/reactome/UniProt2Reactome.txt`, `UniProt2Reactome_All_Levels.txt` | V98 | **téléchargé le 2026-12-03** |
| Reactome : pathway → GO | `data/reactome/Pathways2GoTerms_human.txt` | V98 | **téléchargé le 2026-12-03** (voir note 3) |
| PANTHER | `data/PTHR19.0_human.txt` | PANTHER 19.0 | présent (accès 2026-11-20) |
| GO-CAM | `data/go-cams/json/` (2 370 modèles) + `index-json/` + `json_listing.txt` | release GO 2026-08-05 | **téléchargé le 2026-12-03** |
| Métadonnées GO | `data/go-metadata/gorefs.yaml`, `gaf-eco-mapping.txt` | release GO 2026-08-05 / ECO | **téléchargé le 2026-12-03** (utile pour lire GO_REF et ECO) |
| PathBank | `data/pathbank/pathbank_pathways.csv`, `pathbank_all_proteins.csv` | à lire sur la page | **manquant** (note 1) |

Notes :

1. **PathBank** répond HTTP 403 à tout client non navigateur. Il faut
   télécharger à la main, depuis <https://pathbank.org/downloads>, les archives
   « Pathways » (CSV) et « All proteins » (CSV), les décompresser dans
   `data/pathbank/` sous les noms ci-dessus, puis relancer
   `scripts/download_data.py --manifest-only` et `scripts/build_tables.py`.
   Le code lit déjà ces fichiers (`PathBankReader`) ; tant qu'ils manquent, les
   colonnes PathBank restent vides et la construction le signale.
2. **Dates** : les fichiers ajoutés le 2026-12-03 viennent de « current ». Pour
   Reactome, la release courante est toujours la 98 (vérifié par
   `ContentService/data/database/version`), donc cohérente avec le GAF
   Reactome. Pour GO-CAM, la release GO courante (2026-08-05) est postérieure
   de dix jours à go-basic (2026-07-26) : décalage à déclarer.
3. `Pathways2GoTerms_human.txt` avait été retiré du dépôt au commit `a6696b7`.
   Il est rajouté dans `data/reactome/` parce qu'il sert à apparier un pathway
   et un terme GO « sémantiquement proche » (étape 3) ; à retirer si ce retrait
   était voulu.
4. **Fins de ligne** : avec `core.autocrlf=true`, Git réécrit les fichiers
   texte en CRLF sur Windows ; leur md5 diffère alors de l'original. Le
   manifeste donne donc aussi `sha256_lf_normalised`, identique quel que soit
   le système. Les `.gz` ne sont pas touchés.
5. Le téléchargement Reactome passe par `curl` quand Python refuse le
   certificat du serveur (chaîne jugée expirée par OpenSSL) ; la vérification
   TLS n'est jamais désactivée.

## 2. Reproduire

```powershell
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
.venv\Scripts\python -I scripts\download_data.py
.venv\Scripts\python -I scripts\build_tables.py
.venv\Scripts\python -I scripts\build_spreadsheet.py
.venv\Scripts\python -I scripts\build_rdf.py --force
.venv\Scripts\python -I scripts\run_sparql.py
.venv\Scripts\python -I scripts\eda_2d.py
.venv\Scripts\python -m pytest -q tests
```

Durées mesurées sur le portable de travail : tables 1 min, graphe 2 min 15,
requêtes 5 min environ, analyse exploratoire 40 s. Tous les paramètres sont
dans `config/pipeline.yaml` et `config/data_sources.yaml`.

## 3. Vue 2D : tables fusionnées

Une table par type d'observation, une ligne par observation, jointes par des
identifiants stables. Fichiers dans `data/processed/*.tsv.gz` (référence) et
vue Excel `data/processed/go_pathways_2D.xlsx`.

| Table | Une ligne = | Lignes | Clés de jointure |
|---|---|---|---|
| `annotations` | une ligne de GAF (GOA + GAF Reactome, humain, 3 aspects) | 1 007 762 | `db_object_id`, `go_id` |
| `gene_products` | un produit de gène (UniProtKB, RNAcentral, ComplexPortal) | 39 847 | `db_object_id` |
| `go_terms` | un terme GO | 48 340 | `go_id` |
| `pathways` | un pathway Reactome (humain) ou PANTHER | 3 048 | `resource`, `pathway_id` |
| `pathway_membership` | (protéine, pathway de plus bas niveau, preuve) | 60 841 | `uniprot`, `pathway_id` |
| `gocam_models` | un modèle GO-CAM humain de production | 1 510 | `model_id` |
| `gocam_assertions` | (modèle, activité, gène, terme GO, preuve) | 23 564 | `uniprot`, `go_id` |
| `panther_goslim` | (protéine, terme du GO-slim PANTHER) | 484 960 | `uniprot`, `go_id` |

Colonnes dérivées principales de `annotations` (en plus des 17 colonnes GAF) :
`annotation_id` (fichier:ligne), `negated`, `relation`, `go_id` (alt_id
résolu) et `go_id_raw`, `evidence_group`, `ref_pmid` / `ref_go_ref` /
`ref_reactome`, `with_from_panther_ptn`, `is_isoform`, `also_in_goa` /
`also_in_reactome_gaf`, `go_name`, `depth`, `level1_names`, `branch_*`,
`in_gocam`, `gocam_models`, `gocam_reactome_import`, `gocam_same_reference`,
`ref_reactome_is_pathway`, `gene_in_referenced_reactome_pathway`,
`panther_family`, `in_reactome`, `in_panther_pathway`, `in_pathbank`.

Le classeur Excel contient : README, MANIFEST, `gene_products`,
`annotations_BP` (BP seulement, pour tenir sous la limite d'Excel),
`go_terms_BP`, `pathways`, `pathway_membership`, `gocam_models`,
`gocam_assertions`. Le GO-slim PANTHER reste en TSV.

**Limite du 2D** : une annotation a plusieurs ancêtres GO, un gène plusieurs
pathways imbriqués, un pathway plusieurs parents. En 2D ces champs deviennent
des listes `a|b|c` (`level1_names`, `top_level_ids`) ou des colonnes de
drapeaux. C'est ce que la vue 3D résout.

## 4. Vue 3D : graphe RDF de provenance

`src/godata/graph.py` (classe `ProvenanceGraph`) écrit un graphe RDF de
3 319 483 triplets : magasin Oxigraph `data/processed/oxigraph_store/` et
export `data/processed/go_provenance_graph.nt.gz`. Il contient les annotations
BP (aspect réglable dans `aspects_graph`), toute l'ontologie GO, les produits
de gènes, les pathways et les modèles GO-CAM.

```
 obo:GO_x ──rdfs:subClassOf / BFO:part_of──▶ obo:GO_parent ──▶ … racine BP
    ▲
    │ dl:goTerm
 dl:Annotation ──dl:geneProduct──▶ up:P… ──dl:memberOf──▶ Pathway ◀──dl:hasSubPathway── Pathway parent
    │  dl:evidenceCode ─▶ IDA ─dl:evidenceGroup─▶ experimental        │ dl:goXref ─▶ obo:GO_y
    │  dl:assignedBy ─▶ Reactome / UniProt / GO_Central …             │
    │  dl:reference ─▶ pubmed:… / GO_REF:… / reactome:R-HSA-…         up:P… ─dl:pantherSubfamily─▶ PTHR:SF ─dl:subfamilyOf─▶ PTHR
    │  dl:withFromPantherNode ─▶ PTN…                                  up:P… ─dl:pantherGoSlim─▶ obo:GO_z
    └─ dl:sameGeneTermInGoCam ─▶ gomodel:… (dl:importedFromReactome true|false)
```

Les trois hiérarchies (GO, provenance, pathways) se parcourent à la requête
avec les chemins SPARQL (`(rdfs:subClassOf|obo:BFO_0000050)*`,
`dl:hasSubPathway*`) au lieu d'être aplaties. Le préfixe `dl:` est un
vocabulaire local (`https://example.org/data-leakage/vocab#`). Simplification
assumée : `part_of` est écrit comme une arête directe entre classes.

## 5. Exemples de requêtes (point 3)

Fichiers dans `queries/`, résultats dans `results/sparql/`, temps dans
`results/sparql/run_log.tsv`. Le bloc PREFIX est ajouté par
`scripts/run_sparql.py`.

| # | Question | Ce que la requête montre sur nos données |
|---|---|---|
| q01 | Qui produit les annotations BP, avec quel type de preuve ? | Croisement assigned_by × groupe de preuve (81 lignes). |
| q02 | Propagation : annotations à « DNA repair » ou à un descendant, par ressource | Parcours de la hiérarchie GO à la requête. |
| q03 | C1 : les annotations assigned_by = Reactome citent-elles un pathway qui contient le gène ? | 2 800 oui, 236 citent une réaction ou un autre événement, 1 cite un pathway sans le gène. |
| q04 | C1 via GO-CAM : annotations dont (gène, terme) figure dans un GO-CAM importé de Reactome | 1 574 annotations, dont 507 seulement sont TAS Reactome : l'appariement (gène, terme) seul ne prouve pas la dérivation. |
| q05 | C2 : annotations IBA (nœud PANTHER) de gènes membres d'un pathway PANTHER | Classement des pathways PANTHER les plus concernés. |
| q06 | C3 : articles cités par au moins deux ressources productrices | Ex. PMID 16239144 cité par 4 ressources pour 19 gènes. |
| q07 | Concordance « par construction » : pathways Reactome de DNA Repair et leur terme GO croisé | Ex. GG-NER : 84 membres, 2 portent le terme, 0 hors annotations Reactome. |
| q08 | Hiérarchie Reactome d'un gène (TP53) jusqu'aux pathways de premier niveau | 46 couples (premier niveau, pathway). |
| q09 | Ancêtres GO d'un terme (base-excision repair) avec leur profondeur | 14 ancêtres par is_a et part_of. |
| q10 | Fiche de provenance d'un gène (TP53) : preuve, producteur, références, nœud PANTHER, GO-CAM | 159 annotations BP. |
| q11 | Tableau 2×2 GO « DNA repair » × Reactome « DNA Repair » | 214 gènes dans les deux, 264 GO seul, 130 Reactome seul. |
| q12 | Groupe de preuve selon la profondeur du terme | Spécificité des annotations par type de preuve. |

Requêtes à écrire ensuite, une fois les règles C0 à C3 figées :

- étiqueter chaque paire (annotation, appartenance à un pathway) C0 à C3 et
  compter par catégorie, branche et code de preuve (table de provenance de
  l'annexe B) ;
- construire les ensembles de gènes « sans C1 » et « sans C1 à C3 » pour
  l'étape 2 ;
- tirer l'échantillon stratifié de paires pour le juge IA (étape 3) en
  extrayant les seules métadonnées brutes demandées par le prompt.

## 6. Analyse exploratoire du tableau 2D (point 4)

`scripts/eda_2d.py` produit `results/eda/EDA_summary.md`, 8 figures
(`results/eda/figures/`) et une table par figure (`results/eda/tables/`).
Sections : dimensions par fichier et aspect ; distribution du nombre
d'associations BP par protéine ; GOA par code et groupe de preuve (IC95 de
Wilson) ; proportion d'origine (assigned_by × groupe de preuve) ;
références ; profondeur des termes ; branches de premier niveau ; couverture
des protéines par ressource (lecture type UpSet) ; taille des pathways ;
indicateurs bruts de dépendance ; date des annotations.

Statut : **exploratoire**. Les indicateurs de la section 10 ne sont pas la
classification C0 à C3.
