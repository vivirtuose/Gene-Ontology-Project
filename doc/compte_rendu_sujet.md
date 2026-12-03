# Compte rendu du sujet : « Une preuve ou deux ? »

Lecture de `doc/Sujet (FR).pdf` (UE Programmation, M2 Bioinformatique,
2026-2027 ; groupes de 3 à 4, 4 semaines). Ce compte rendu distingue ce que
dit le sujet (§1 à §6) de ce que la préparation des données en déduit (§7).

## 1. Problème posé

On présente souvent côte à côte un enrichissement en termes GO et un
enrichissement en pathways (Reactome, PANTHER, PathBank), et l'on prend leur
accord pour une confirmation mutuelle. Or ces ressources ne sont pas
indépendantes : une partie des annotations GO est produite à partir des banques
de pathways, et certaines banques s'appuient sur GO ou sur les mêmes familles de
protéines. Une même preuve peut donc être comptée deux fois. C'est la « fuite »
qui donne son nom au projet : de l'information circule d'une source à l'autre
et gonfle artificiellement la concordance.

Liens cités par le sujet (§1), présentés comme des hypothèses issues de la
littérature, **à vérifier sur les fichiers utilisés et non à supposer** :

| Mécanisme | Énoncé du sujet |
|---|---|
| Reactome contributeur de GO | Le GAF fourni par Reactome compte environ 100 000 associations, toutes TAS. |
| Pathways2GO | Les pathways humains de Reactome sont convertis en modèles GO-CAM, d'où sortent des annotations GO standard. |
| Arbres PANTHER | Les annotations IBA sont faites sur les arbres de familles PANTHER, qui servent aussi aux pathways et au GO-slim PANTHER. |
| Publications communes | Des ressources distinctes peuvent citer les mêmes articles. |

Le périmètre est fixé : aspect **Biological Process** seulement, **Homo
sapiens** seulement, **KEGG exclu** (licence).

## 2. Objectifs : trois questions de recherche

- **Q1 (descriptive).** Quelle part des annotations GO BP humaines dérive,
  directement ou indirectement, d'une banque de pathways ? Par quels mécanismes,
  et dans quelles branches de BP ?
- **Q2 (confirmatoire).** La concordance entre enrichissements GO BP et
  enrichissements pathways baisse-t-elle quand on retire les annotations
  circulaires ? De combien, et pour quelles listes de gènes ?
- **Q3 (confirmatoire).** Un grand modèle de langage (Claude) sait-il juger si
  deux preuves sont indépendantes ? Quelles dépendances lui échappent ?

## 3. Données (tableau 1 du sujet)

| Source | Contenu utilisé |
|---|---|
| GOA humain (GAF) | Annotations GO, aspect BP : code de preuve, référence, With/From, assigned_by |
| Ontologie GO (go-basic) | Hiérarchie is_a / part_of pour la propagation |
| Modèles GO-CAM | Modèles du consortium GO, dont ceux convertis depuis Reactome |
| Reactome | Hiérarchie des pathways, correspondances protéine → pathway, GAF fourni au consortium GO |
| PANTHER | Pathways, GO-slim, familles de protéines |
| PathBank | Pathways humains, sous-ensemble filtré à définir (la version 2.0 contient beaucoup de pathways quasi redondants) |
| Listes de gènes | Une vingtaine de listes publiques, de préférence indépendantes des annotations curées : expression différentielle (Expression Atlas) et cribles CRISPR (BioGRID ORCS) |

Exigence de traçabilité : toutes les versions sont figées au démarrage et
consignées (date, numéro de version, somme de contrôle ; md5 dans le modèle de
pré-enregistrement).

## 4. Moyens : plan expérimental

### Étape 1 (Q1) : reconstruire la provenance

Construire un **graphe de provenance** qui relie chaque annotation GO BP
humaine à ses sources : ressource productrice, code de preuve, références,
modèle GO-CAM éventuel, famille PANTHER ou entité Reactome éventuelle. Classer
chaque relation annotation / appartenance à un pathway selon une typologie
indicative, à préciser et figer :

| Catégorie | Définition indicative |
|---|---|
| C0 Indépendante | Ressources différentes, références différentes, aucune dérivation documentée |
| C1 Dérivation directe | L'annotation GO est produite par la banque de pathways ou à partir d'elle (assigned_by = Reactome, annotation issue d'un GO-CAM converti depuis Reactome) |
| C2 Base commune | Même structure sous-jacente (famille PANTHER pour une annotation IBA et un pathway PANTHER) |
| C3 Référence partagée | Au moins une publication commune |

Puis quantifier la part de chaque catégorie, globalement, par code de preuve,
par ressource et par branche de BP (descendants de « DNA repair », de
« response to stimulus »…).

### Étape 2 (Q2) : rejouer des enrichissements

Pour chaque liste de gènes : enrichissement GO BP avec toutes les annotations,
puis sans C1, puis sans C1 à C3 ; enrichissement par banque de pathways.
Mesurer la concordance GO / pathways selon une définition fixée à l'avance
(pistes : part des pathways significatifs associés à un terme GO significatif
partageant assez de gènes moteurs, corrélation des rangs, Jaccard sur les gènes
moteurs). Comparer à un **modèle nul** : listes aléatoires appariées en taille
et en degré d'annotation. Choix à justifier et pré-enregistrer : test
(hypergéométrique), univers, correction multiple, seuils, tailles min/max des
ensembles, propagation ou non aux ancêtres.

### Étape 3 (Q3) : un LLM détecte-t-il le double comptage ?

Échantillon de paires de preuves gène → fonction (annotation GO BP +
appartenance du même gène à un pathway sémantiquement proche), stratifié par
C0 à C3 (vérité terrain de l'étape 1). Claude est interrogé par l'API avec le
prompt standard de l'annexe A, trois requêtes indépendantes par paire, ordre
des preuves tiré au hasard, identifiant du modèle, date et réponse brute
archivés. Mesures : exactitude, sensibilité, spécificité par catégorie,
calibration de la confiance, stabilité entre requêtes, comparaison à des juges
simples (réponse constante, règle fondée sur assigned_by).

**Règle anti-fuite** : le prompt ne contient que les métadonnées brutes des
deux preuves, sans la catégorie attendue ni indice sur la construction de la
vérité terrain. Les séances de requêtes se font avec l'enseignant.

### Statistiques attendues

- Q1 : proportions avec intervalles de confiance.
- Q2 : comparaison appariée avant / après retrait (Wilcoxon signé + taille
  d'effet, ou modèle mixte avec la liste en effet aléatoire), comparaison au
  modèle nul.
- Q3 : exactitude avec IC, McNemar contre les références, analyse par catégorie.
- Correction pour tests multiples définie dans le pré-enregistrement.

## 5. Cadre méthodologique

- **Phase pilote** d'environ une semaine sur un petit échantillon de gènes
  (comprendre les fichiers, tester les règles), puis **pré-enregistrement OSF**
  au plus tard en début de semaine 2, avant l'extraction complète de la
  provenance et avant tout enrichissement sur les listes retenues.
- Le pré-enregistrement fige : règles C0 à C3 (principal degré de liberté de
  l'étude), listes de gènes et protocole d'enrichissement, définition de la
  concordance et modèle nul, protocole du juge IA.
- Q1 est descriptive ; Q2 et Q3 sont confirmatoires. Toute déviation est
  permise mais déclarée ; toute analyse exploratoire est étiquetée comme telle.

## 6. Exigences logicielles, livrables, évaluation

- Python orienté objet (classes annotations / preuves / ressources,
  `ProvenanceGraph`, interface commune de lecteurs de formats, interfaces
  `EnrichmentTest` et `Judge`, orchestrateur), GOATOOLS possible derrière nos
  propres interfaces.
- Paramètres dans des fichiers YAML ou JSON, jamais en dur ; environnement
  reproductible (conda / pixi), versions consignées ; dépôt Git lisible ; tests
  unitaires sur lecture des formats, propagation, classification, concordance.
- Résultats tabulaires au format minimal de l'annexe B (provenance,
  enrichissement, juge IA).
- Livrables : pré-enregistrement OSF ; dépôt documenté (règles, tables de
  provenance, transcriptions brutes du LLM) ; tableaux complets ; article en
  anglais au format NAR Genomics and Bioinformatics (6 à 8 pages) avec une
  section sur les déviations.
- Évaluation : qualité du pré-enregistrement et respect du protocole, qualité
  du code, rigueur de la provenance et des statistiques, qualité de l'article.

## 7. Ce que la préparation des données en retient

Mon rôle se limite à préparer les données. Le tableau ci-dessous relie chaque
besoin du sujet aux champs qui le servent, et à ce que l'on a vérifié sur les
fichiers figés (chiffres de `results/eda/` et `results/sparql/`).

| Besoin | Champs utilisés | Vérification sur nos versions |
|---|---|---|
| C1 par assigned_by | GAF col. 15 | 3 037 annotations BP de GOA ont assigned_by = Reactome, toutes TAS, toutes avec une référence `Reactome:R-HSA-…`. 2 800 citent un pathway dont le gène est membre (requête q03). |
| C1 par le GAF Reactome | GAF Reactome | L'ordre de grandeur « 100 000 associations » est confirmé (111 890 lignes, dont 97 286 humaines), mais l'essentiel est CC (89 444) ; seules 3 092 lignes humaines sont BP. Le fichier contient aussi d'autres espèces : il faut filtrer `taxon:9606`. 98,0 % de ses lignes BP sont déjà dans GOA avec assigned_by = Reactome : il ne faut pas les compter deux fois. |
| C1 par GO-CAM | JSON GO-CAM | Seuls 133 modèles de production humains sont importés de Reactome (`gomodel:R-HSA-*`) sur 1 510 modèles humains, loin de « l'ensemble des pathways humains » annoncé. 1 572 annotations BP de GOA ont le même couple (gène, terme) qu'un de ces modèles. Le GAF ne donne pas l'identifiant du modèle source : le lien se fait par appariement (gène, terme, référence). |
| C2 par PANTHER | GAF col. 8 (With/From), fichier PANTHER | 100 % des 26 241 annotations BP IBA citent un nœud d'arbre `PANTHER:PTN…` en With/From, avec GO_REF:0000033 et assigned_by = GO_Central. 5 534 concernent un gène membre d'un pathway PANTHER. |
| C3 par publication | GAF col. 6 | Les PMID ne sont présents que pour une partie des annotations (0 % des IBA et des IEA). Les fichiers Reactome téléchargés ne donnent pas les PMID des pathways : C3 entre GO et Reactome demandera une source supplémentaire (Reactome ContentService) à décider au pré-enregistrement. |
| Autre dérivation non listée | GO_REF | GO_REF:0000041 (« UniPathway vocabulary mapping ») produit 1 112 annotations BP à partir d'une base de pathways tierce : à trancher dans les règles. |
| Propagation | go-basic is_a + part_of | 48 340 termes, version 2026-07-26 = version déclarée dans l'en-tête du GAF GOA. |
| PathBank | Fichiers CSV | Non téléchargeable par script (HTTP 403 pour les clients non navigateurs) : téléchargement manuel requis. |

Points de vigilance pour le pré-enregistrement :

1. **Doublons GOA / GAF Reactome** : décider si l'unité d'analyse est la ligne
   GAF ou le couple (gène, terme) ; la table `annotations` garde les deux
   fichiers avec les drapeaux `also_in_goa` et `also_in_reactome_gaf`.
2. **Qualificatif NOT** (613 lignes BP), **isoformes** (3 459 lignes BP),
   **produits non protéiques** (RNAcentral, ComplexPortal) : à inclure ou
   exclure explicitement.
3. **Identifiants secondaires** (alt_id) : résolus vers l'identifiant
   principal (`go_id`), l'original est gardé dans `go_id_raw`.
4. **Versions** : GOA et go-basic sont de juillet 2026, Reactome de la
   release 98 (octobre 2026), GO-CAM de la release GO du 2026-08-05. Ce décalage
   est à déclarer.
5. **Connaissance préalable des données** : l'analyse exploratoire faite ici
   porte sur les fichiers d'annotation et de pathways, pas sur les listes de
   gènes ni sur des enrichissements. Elle doit être déclarée dans la section
   1.3 du pré-enregistrement (phase pilote).
