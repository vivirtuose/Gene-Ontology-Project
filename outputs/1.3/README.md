# Task 1.3 – Data, versions and md5

Goal of the task (Gantt, Florian's sheet): make the data files available to the whole team,
versioned and verifiable, so that a `git pull` is enough to rerun the scripts.

## Content of this folder

| File | Role |
|---|---|
| `00_versions.tsv` | One row per data file: source, file, path, md5, bytes, version, download link, download date, version date, remark. |
| `config.py` | Paths of all data files (`CHEMINS` dictionary), computed from the repository root. |
| `README.md` | This file. |

Check that all data files are present:

```
python outputs/1.3/config.py
```

Use the paths in a script located in `scripts/<folder>/`:

```python
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "outputs" / "1.3"))
from config import CHEMINS

import pandas as pd
gaf = pd.read_csv(CHEMINS["gaf_reactome"], sep="\t", comment="!", header=None)
```

pandas reads `.gz` files, and `.zip` files containing a single file, directly.

## Data files added or moved

`data/` is now organised by source. Files that were already there were only moved, not
modified.

```
data/
  go/          go-basic.obo, HUMAN-uniprot.gaf.gz
  reactome/    gene_association.reactome.gz, ReactomePathways.txt,
               ReactomePathwaysRelation.txt, UniProt2Reactome_All_Levels.zip
  panther/     PTHR19.0_human.txt
  go-cams/     json/, index-json/, metadata/
  PathBank/    pathbank_{primary,all}_{proteins,pathways}.csv.zip
```

| File | Status | Version | Source |
|---|---|---|---|
| `go/go-basic.obo` | moved | GO releases/2026-07-26 | "Download ontology" page of geneontology.org |
| `go/HUMAN-uniprot.gaf.gz` | moved | GAF 2.2, UniProt, 2026-07-28 (GO 2026-07-26) | "Download annotations by organism" page (exact URL to be confirmed) |
| `reactome/gene_association.reactome.gz` | moved | Reactome v98 | https://download.reactome.org/98/gene_association.reactome.gz |
| `reactome/ReactomePathways.txt` | moved | Reactome v98 | https://download.reactome.org/98/ReactomePathways.txt |
| `reactome/ReactomePathwaysRelation.txt` | **added** | Reactome v98 | https://download.reactome.org/98/ReactomePathwaysRelation.txt |
| `reactome/UniProt2Reactome_All_Levels.zip` | moved | Reactome v98 | https://download.reactome.org/98/UniProt2Reactome_All_Levels.txt (zipped: the .txt is 118 MB, above GitHub's 100 MB limit) |
| `panther/PTHR19.0_human.txt` | moved | PANTHER 19.0 | https://data.pantherdb.org/ftp/sequence_classifications/current_release/PANTHER_Sequence_Classification_files/PTHR19.0_human |
| `go-cams/json/` (1 520 models) | **added** | GO release 2026-08-05 | https://release.geneontology.org/2026-08-05/go-cams/json/ |
| `go-cams/index-json/index_all_models.json` | **added** | list of 2026-12-15 | https://api.geneontology.org/api/taxon/NCBITaxon:9606/models |
| `go-cams/metadata/md5_modeles.tsv` | **added** | | md5, title, Reactome origin and modification date of each model |
| `go-cams/metadata/telechargement.log.tsv` | **added** | | date, source and summary of the model download |
| `PathBank/*.csv.zip` (4 files) | **added** | files generated in 2019 | https://pathbank.org/downloads |

The md5 of each file is in `00_versions.tsv`.

### GO-CAM models

- 1 520 human models (NCBITaxon:9606), in the gocam-py JSON format.
- 133 are converted from Reactome: their identifier starts with `R-HSA-` and their
  `provided_by` is `https://reactome.org`. The other 1 387 are curated by hand.
- Recommended reading with gocam-py:
  `Model.model_validate_json(Path(...).read_text())`.

### PathBank

- **Primary pathways** (2 687 pathways): subset without the near-redundant variants.
  A natural candidate for the filter of §3.3 of the pre-registration.
- **All pathways** (110 242 pathways in the CSV): kept to justify the filter and for the
  robustness analysis (§7.3).
- `*_proteins` files: one row per protein × pathway (columns `Uniprot ID`, `Species`,
  `Pathway Subject`…). All species: filter on `Species == "Homo sapiens"`.

## Scripts added (`scripts/` folder)

| Script | Role |
|---|---|
| `scripts/donnees/telecharger_gocam.py` | Downloads the GO-CAM models listed in the index, retries on error, does not download again what is already there, writes md5 and log to `data/go-cams/metadata/`. |
| `scripts/donnees/generer_versions.py` | Recomputes md5 and sizes and regenerates `00_versions.tsv`. Versions, links and dates are entered in the script. |
| `scripts/R/Projet_grp2_mise_en_forme_donnee.R` | Existing R script, only moved. Its read paths do not match the files and still have to be updated. |

## Points of attention

- **md5 of text files**: on Windows, Git (`core.autocrlf=true`) converts line endings on
  disk, which changes the local md5. The md5 values in `00_versions.tsv` are computed on
  the original line endings (LF), so they match the official file and are the same on every
  machine. To check by hand on Windows, remove the `\r` first.
- **Version gaps**: the GO-CAMs come from GO release 2026-08-05, while go-basic and the GOA
  GAF rely on GO 2026-07-26. The R-HSA models are all dated 2026-07-02, so they come from a
  Reactome release older than v98. Gap to be reported in the deviation log (task 0.3).
- **PathBank**: the project brief cites PathBank 2.0 (2024), but the downloadable files date
  from 2019. To be reported to the client.
- **Reactome v99** was released on 2026-12-15. The project stays on v98 so that the
  Reactome files are consistent with each other.
- **Git**: `data/` is in `.gitignore`. To add a new data file, use `git add -f`.
