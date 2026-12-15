"""Chemins des fichiers de données du projet (tâche 1.3).

Tous les chemins partent de la racine du dépôt, quel que soit le dossier d'où le script est lancé.
Versions, sources et md5 : outputs/1.3/00_versions.tsv.

Usage, depuis un script de scripts/ :
    from config import CHEMINS, DATA
    gaf = pd.read_csv(CHEMINS["gaf_reactome"], sep="\t", comment="!", header=None)
depuis un sous-dossier (ex. scripts/donnees/) :
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
Les fichiers .gz et .zip (un seul fichier dedans) se lisent directement avec pandas.
Vérifier que tous les fichiers sont là : python scripts/config.py
"""

from pathlib import Path

RACINE = Path(__file__).resolve().parents[1]
DATA = RACINE / "data"
OUTPUTS = RACINE / "outputs"

# Dossiers par source
GO_DIR = DATA / "go"
REACTOME_DIR = DATA / "reactome"
PANTHER_DIR = DATA / "panther"
GOCAM_DIR = DATA / "go-cams"
PATHBANK_DIR = DATA / "PathBank"

CHEMINS = {
    # GO : ontologie et annotations humaines (GOA)
    "go_basic": GO_DIR / "go-basic.obo",
    "gaf_goa_humain": GO_DIR / "HUMAN-uniprot.gaf.gz",
    # Reactome v98
    "gaf_reactome": REACTOME_DIR / "gene_association.reactome.gz",
    "reactome_pathways": REACTOME_DIR / "ReactomePathways.txt",
    "reactome_relations": REACTOME_DIR / "ReactomePathwaysRelation.txt",
    "uniprot2reactome": REACTOME_DIR / "UniProt2Reactome_All_Levels.zip",
    # PANTHER 19.0
    "panther_humain": PANTHER_DIR / "PTHR19.0_human.txt",
    # GO-CAM, release GO 2026-08-05
    "gocam_json": GOCAM_DIR / "json",
    "gocam_index": GOCAM_DIR / "index-json" / "index_all_models.json",
    "gocam_md5": GOCAM_DIR / "metadata" / "md5_modeles.tsv",
    "gocam_journal": GOCAM_DIR / "metadata" / "telechargement.log.tsv",
    # PathBank (fichiers de 2019)
    "pathbank_primary_proteins": PATHBANK_DIR / "pathbank_primary_proteins.csv.zip",
    "pathbank_primary_pathways": PATHBANK_DIR / "pathbank_primary_pathways.csv.zip",
    "pathbank_all_proteins": PATHBANK_DIR / "pathbank_all_proteins.csv.zip",
    "pathbank_all_pathways": PATHBANK_DIR / "pathbank_all_pathways.csv.zip",
    # Table des versions
    "versions": OUTPUTS / "1.3" / "00_versions.tsv",
}


def verifier() -> list[str]:
    """Renvoie les chemins attendus qui n'existent pas (liste vide si tout est là)."""
    return [f"{cle}: {p}" for cle, p in CHEMINS.items() if not p.exists()]


if __name__ == "__main__":
    manquants = verifier()
    if manquants:
        print("Fichiers manquants :", *manquants, sep="\n  ")
        raise SystemExit(1)
    print(f"Les {len(CHEMINS)} chemins existent (racine : {RACINE}).")
