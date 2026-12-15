# Tâche 1.3 : données, versions et md5

Objectif de la tâche (Gantt, fiche Florian) : rendre les fichiers de données disponibles à toute
l'équipe, versionnés et vérifiables, pour qu'un `git pull` suffise à relancer les scripts.

## Contenu de ce dossier

| Fichier | Rôle |
|---|---|
| `00_versions.tsv` | Une ligne par fichier de données : source, fichier, chemin, md5, octets, version, lien de téléchargement, date de téléchargement, date de version, remarque. |
| `config.py` | Chemins de tous les fichiers de données (dictionnaire `CHEMINS`), calculés depuis la racine du dépôt. |
| `README.md` | Ce fichier. |

Vérifier que tous les fichiers de données sont présents :

```
python outputs/1.3/config.py
```

Utiliser les chemins dans un script de `scripts/<dossier>/` :

```python
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "outputs" / "1.3"))
from config import CHEMINS

import pandas as pd
gaf = pd.read_csv(CHEMINS["gaf_reactome"], sep="\t", comment="!", header=None)
```

pandas lit directement les `.gz` et les `.zip` qui ne contiennent qu'un fichier.

## Fichiers de données ajoutés ou déplacés

`data/` est maintenant rangé par source. Les fichiers déjà présents ont seulement été déplacés,
pas modifiés.

```
data/
  go/          go-basic.obo, HUMAN-uniprot.gaf.gz
  reactome/    gene_association.reactome.gz, ReactomePathways.txt,
               ReactomePathwaysRelation.txt, UniProt2Reactome_All_Levels.zip
  panther/     PTHR19.0_human.txt
  go-cams/     json/, index-json/, metadata/
  PathBank/    pathbank_{primary,all}_{proteins,pathways}.csv.zip
```

| Fichier | Statut | Version | Source |
|---|---|---|---|
| `go/go-basic.obo` | déplacé | GO releases/2026-07-26 | page « Download ontology » de geneontology.org |
| `go/HUMAN-uniprot.gaf.gz` | déplacé | GAF 2.2, UniProt, 2026-07-28 (GO 2026-07-26) | page « Download annotations by organism » (URL exacte à confirmer) |
| `reactome/gene_association.reactome.gz` | déplacé | Reactome v98 | https://download.reactome.org/98/gene_association.reactome.gz |
| `reactome/ReactomePathways.txt` | déplacé | Reactome v98 | https://download.reactome.org/98/ReactomePathways.txt |
| `reactome/ReactomePathwaysRelation.txt` | **ajouté** | Reactome v98 | https://download.reactome.org/98/ReactomePathwaysRelation.txt |
| `reactome/UniProt2Reactome_All_Levels.zip` | déplacé | Reactome v98 | https://download.reactome.org/98/UniProt2Reactome_All_Levels.txt (compressé en zip : le .txt fait 118 Mo, au-dessus de la limite GitHub de 100 Mo) |
| `panther/PTHR19.0_human.txt` | déplacé | PANTHER 19.0 | https://data.pantherdb.org/ftp/sequence_classifications/current_release/PANTHER_Sequence_Classification_files/PTHR19.0_human |
| `go-cams/json/` (1 520 modèles) | **ajouté** | release GO 2026-08-05 | https://release.geneontology.org/2026-08-05/go-cams/json/ |
| `go-cams/index-json/index_all_models.json` | **ajouté** | liste du 2026-12-15 | https://api.geneontology.org/api/taxon/NCBITaxon:9606/models |
| `go-cams/metadata/md5_modeles.tsv` | **ajouté** | | md5, titre, origine Reactome et date de modification de chaque modèle |
| `go-cams/metadata/telechargement.log.tsv` | **ajouté** | | date, source et bilan du téléchargement des modèles |
| `PathBank/*.csv.zip` (4 fichiers) | **ajouté** | fichiers générés en 2019 | https://pathbank.org/downloads |

Les md5 de chaque fichier sont dans `00_versions.tsv`.

### Modèles GO-CAM

- 1 520 modèles humains (NCBITaxon:9606), au format JSON de gocam-py.
- 133 sont convertis depuis Reactome : leur identifiant commence par `R-HSA-` et leur
  `provided_by` vaut `https://reactome.org`. Les 1 387 autres sont curés à la main.
- Lecture recommandée avec gocam-py :
  `Model.model_validate_json(Path(...).read_text())`.

### PathBank

- **Primary pathways** (2 687 pathways) : sous-ensemble sans les variantes quasi redondantes.
  C'est un candidat naturel pour le filtre du §3.3 du pré-enregistrement.
- **All pathways** (110 242 pathways dans le CSV) : gardé pour justifier le filtre et pour l'analyse de
  robustesse (§7.3).
- Fichiers `*_proteins` : une ligne par protéine × pathway (colonnes `Uniprot ID`, `Species`,
  `Pathway Subject`…). Toutes espèces : filtrer sur `Species == "Homo sapiens"`.

## Scripts ajoutés (dossier `scripts/`)

| Script | Rôle |
|---|---|
| `scripts/donnees/telecharger_gocam.py` | Télécharge les modèles GO-CAM listés dans l'index, réessaie en cas d'erreur, ne retélécharge pas ce qui est déjà là, écrit md5 et journal dans `data/go-cams/metadata/`. |
| `scripts/donnees/generer_versions.py` | Recalcule les md5 et les tailles et régénère `00_versions.tsv`. Versions, liens et dates sont saisis dans le script. |
| `scripts/R/Projet_grp2_mise_en_forme_donnee.R` | Script R existant, seulement déplacé. Ses chemins de lecture ne correspondent pas aux fichiers et restent à mettre à jour. |

## Points d'attention

- **md5 des fichiers texte** : sous Windows, Git (`core.autocrlf=true`) convertit les fins de
  ligne sur le disque, ce qui change le md5 local. Les md5 de `00_versions.tsv` sont calculés
  sur les fins de ligne d'origine (LF), donc identiques au fichier officiel et sur toutes les
  machines. Pour vérifier à la main sous Windows, retirer d'abord les `\r`.
- **Versions décalées** : les GO-CAM viennent de la release GO 2026-08-05, alors que go-basic
  et le GAF GOA reposent sur GO 2026-07-26. Les modèles R-HSA sont tous datés du 2026-07-02,
  donc issus d'une release Reactome antérieure à la v98. Écart à déclarer dans le journal des
  déviations (tâche 0.3).
- **PathBank** : le sujet cite PathBank 2.0 (2024), mais les fichiers téléchargeables datent
  de 2019. À signaler au client.
- **Reactome v99** est sortie le 2026-12-15. Le projet reste en v98 pour que les fichiers
  Reactome soient cohérents entre eux.
- **Git** : `data/` est dans `.gitignore`. Pour ajouter un nouveau fichier de données,
  utiliser `git add -f`.
