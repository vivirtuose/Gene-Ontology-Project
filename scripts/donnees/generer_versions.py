"""Génère outputs/1.3/00_versions.tsv : un fichier de données par ligne, avec md5 calculé sur place.

Usage (depuis n'importe où) : python scripts/donnees/generer_versions.py
Les versions, liens et dates sont saisis à la main dans LIGNES ; md5 et tailles sont recalculés.
Pour les fichiers texte, md5 et taille portent sur le contenu en fins de ligne LF (tel que
distribué), pour être identiques sous Windows, Linux et macOS.
"""
import hashlib
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "outputs" / "1.3"))
from config import CHEMINS, RACINE as ROOT  # noqa: E402

TEXTE = {".obo", ".txt", ".tsv", ".csv"}  # md5 calculé sur le contenu en fins de ligne LF


def contenu(p: Path) -> bytes:
    b = p.read_bytes()
    return b.replace(b"\r\n", b"\n") if p.suffix in TEXTE else b


def md5(p: Path) -> str:
    return hashlib.md5(contenu(p)).hexdigest()


R98 = "https://download.reactome.org/98/"
PB = "https://pathbank.org/downloads (lien « Download »)"
# source, chemin, version, lien, date_telechargement, date_version, remarque
LIGNES = [
    ("GO", "data/go/go-basic.obo", "GO data-version releases/2026-07-26",
     "https://purl.obolibrary.org/obo/go/go-basic.obo (page « Download ontology »)",
     "2026-11-20", "2026-07-26", "format-version 1.2"),
    ("GO", "data/go/HUMAN-uniprot.gaf.gz", "GAF 2.2, généré par UniProt, GO 2026-07-26",
     "https://geneontology.org/docs/download-go-annotations/ (« Download annotations by organism », URL exacte à confirmer)",
     "2026-11-20", "2026-07-28 19:42", "date-generated de l'en-tête du GAF"),
    ("Reactome", "data/reactome/gene_association.reactome.gz", "Reactome v98 (GAF 2.2)",
     R98 + "gene_association.reactome.gz", "2026-11-20", "2026-10-19",
     "md5 identique au fichier officiel v98 ; date-generated de l'en-tête"),
    ("Reactome", "data/reactome/ReactomePathways.txt", "Reactome v98",
     "https://reactome.org/download/current/ReactomePathways.txt (archive : " + R98 + "ReactomePathways.txt)",
     "2026-11-20", "2026-10-18 04:47", "pas de date interne : Last-Modified du serveur ; md5 identique au fichier officiel v98"),
    ("Reactome", "data/reactome/ReactomePathwaysRelation.txt", "Reactome v98",
     R98 + "ReactomePathwaysRelation.txt", "2026-12-15", "2026-10-22 03:51",
     "pas de date interne : Last-Modified du serveur ; colonnes parent, enfant ; toutes espèces"),
    ("Reactome", "data/reactome/UniProt2Reactome_All_Levels.zip", "Reactome v98",
     R98 + "UniProt2Reactome_All_Levels.txt", "2026-12-03", "",
     "zip créé localement (le .txt fait 118 295 910 octets > 100 Mo GitHub) ; date de version non accessible, date du téléchargement"),
    ("Reactome", "data/reactome/UniProt2Reactome_All_Levels.zip!UniProt2Reactome_All_Levels.txt", "Reactome v98",
     R98 + "UniProt2Reactome_All_Levels.txt", "2026-12-03", "",
     "md5 du .txt d'origine contenu dans le zip ; taille identique au fichier officiel v98"),
    ("PANTHER", "data/panther/PTHR19.0_human.txt", "PANTHER 19.0",
     "https://data.pantherdb.org/ftp/sequence_classifications/current_release/PANTHER_Sequence_Classification_files/PTHR19.0_human",
     "2026-11-20", "2024-06-20 19:04", "md5 identique au fichier officiel 19.0"),
    ("GO-CAM", "data/go-cams/index-json/index_all_models.json", "liste des modèles NCBITaxon:9606",
     "https://api.geneontology.org/api/taxon/NCBITaxon:9606/models", "2026-12-15", "",
     "1520 modèles dont 133 R-HSA (convertis depuis Reactome)"),
    ("GO-CAM", "data/go-cams/json/", "release GO 2026-08-05",
     "https://release.geneontology.org/2026-08-05/go-cams/json/", "2026-12-15", "2026-08-05",
     "1520 fichiers JSON ; md5 par modèle dans data/go-cams/metadata/md5_modeles.tsv (md5 ci-contre = celui de cette table)"),
    ("PathBank", "data/PathBank/pathbank_primary_proteins.csv.zip", "PathBank (pathways primaires)", PB,
     "2026-12-15", "2019-10-18", "protéine -> pathway, colonne Uniprot ID ; toutes espèces"),
    ("PathBank", "data/PathBank/pathbank_primary_pathways.csv.zip", "PathBank (pathways primaires)", PB,
     "2026-12-15", "2019-08-16", "pathways avec Subject (catégorie) et description"),
    ("PathBank", "data/PathBank/pathbank_all_proteins.csv.zip", "PathBank (tous les pathways)", PB,
     "2026-12-15", "2019-10-18", "protéine -> pathway ; toutes espèces"),
    ("PathBank", "data/PathBank/pathbank_all_pathways.csv.zip", "PathBank (tous les pathways)", PB,
     "2026-12-15", "2019-08-15", "le sujet cite PathBank 2.0 (2024) mais les fichiers datent de 2019 : à signaler"),
]

ENTETE = ["source", "fichier", "chemin", "md5", "octets", "version", "lien_telechargement",
          "date_telechargement", "date_version", "remarque"]

out = ["\t".join(ENTETE)]
for source, chemin, version, lien, dtel, dver, rem in LIGNES:
    if "!" in chemin:  # fichier dans une archive
        arch, membre = chemin.split("!")
        with zipfile.ZipFile(ROOT / arch) as z:
            b = z.read(membre)
        m, taille, nom = hashlib.md5(b).hexdigest(), len(b), membre
    elif chemin.endswith("/"):
        p = ROOT / "data/go-cams/metadata/md5_modeles.tsv"
        m, taille = md5(p), sum(f.stat().st_size for f in (ROOT / chemin).glob("*.json"))
        nom = "json/ (1520 modèles)"
    else:
        p = ROOT / chemin
        m, taille, nom = md5(p), len(contenu(p)), p.name
    out.append("\t".join([source, nom, chemin, m, str(taille), version, lien, dtel, dver, rem]))

CHEMINS["versions"].write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
print("\n".join(out))
