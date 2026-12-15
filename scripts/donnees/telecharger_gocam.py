"""Télécharge les modèles GO-CAM listés dans un index, au format JSON (gocam-py).

Source : https://current.geneontology.org/go-cams/json/<id>.json
Index  : réponse de https://api.geneontology.org/api/taxon/NCBITaxon:9606/models
         (liste de {"gocam": "http://model.geneontology.org/<id>"}), ou fichier texte
         d'URL / d'identifiants, un par ligne (ex. URL AmiGO).

Usage (depuis la racine du dépôt ; chemins par défaut lus dans outputs/1.3/config.py) :
    python scripts/donnees/telecharger_gocam.py              # index humain -> data/go-cams/json/
    python scripts/donnees/telecharger_gocam.py --index ma_selection.txt --sortie autre_dossier

Produit :
    <sortie>/<id>.json        un fichier par modèle
    dans <metadata> (défaut : data/go-cams/metadata/) :
    md5_modeles.tsv  id, fichier, octets, md5, titre, provided_by_reactome, date_modified
    telechargement.log.tsv  date du téléchargement, source, index et md5 de l'index, bilan
Les fichiers déjà présents et valides ne sont pas retéléchargés (sauf --forcer).
"""

import argparse
import datetime as dt
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "outputs" / "1.3"))
from config import CHEMINS, GOCAM_DIR  # noqa: E402

URL_MODELE = "https://current.geneontology.org/go-cams/json/{id}.json"
USER_AGENT = "gene-ontology-project/1.0 (M2 bioinformatique, Rennes)"


def lire_index(chemin: Path) -> list[str]:
    """Renvoie les identifiants de modèles (sans préfixe), dans l'ordre, sans doublon."""
    texte = chemin.read_text(encoding="utf-8")
    if chemin.suffix == ".json":
        brut = [x["gocam"] for x in json.loads(texte)]
    else:
        brut = [ligne.strip() for ligne in texte.splitlines() if ligne.strip()]
    ids = [b.rstrip("/").rsplit("/", 1)[-1].removeprefix("gomodel:") for b in brut]
    return list(dict.fromkeys(ids))


def md5(octets: bytes) -> str:
    return hashlib.md5(octets).hexdigest()


def valide(octets: bytes, id_modele: str) -> dict | None:
    try:
        m = json.loads(octets)
    except ValueError:
        return None
    return m if m.get("id") == f"gomodel:{id_modele}" else None


def telecharger(id_modele: str, sortie: Path, forcer: bool, essais: int = 4) -> tuple:
    fichier = sortie / f"{id_modele}.json"
    if fichier.exists() and not forcer:
        octets = fichier.read_bytes()
        m = valide(octets, id_modele)
        if m is not None:
            return id_modele, "deja_present", octets, m, ""
    erreur = ""
    for essai in range(essais):
        try:
            req = urllib.request.Request(URL_MODELE.format(id=id_modele),
                                         headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=60) as r:
                octets = r.read()
            m = valide(octets, id_modele)
            if m is None:
                erreur = "JSON invalide ou id inattendu"
            else:
                fichier.write_bytes(octets)
                return id_modele, "telecharge", octets, m, ""
        except urllib.error.HTTPError as e:
            erreur = f"HTTP {e.code}"
            if e.code == 404:
                break
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            erreur = f"{type(e).__name__}: {e}"
        time.sleep(2 ** essai)
    return id_modele, "echec", b"", None, erreur


def vient_de_reactome(m: dict) -> bool:
    """Vrai si une provenance du modèle cite reactome.org."""
    pile = [m]
    while pile:
        o = pile.pop()
        if isinstance(o, dict):
            pb = o.get("provided_by")
            if pb and any("reactome.org" in p for p in (pb if isinstance(pb, list) else [pb])):
                return True
            pile.extend(o.values())
        elif isinstance(o, list):
            pile.extend(o)
    return False


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--index", type=Path, default=CHEMINS["gocam_index"])
    p.add_argument("--sortie", type=Path, default=CHEMINS["gocam_json"])
    p.add_argument("--metadata", type=Path, default=GOCAM_DIR / "metadata",
                   help="dossier de md5_modeles.tsv et telechargement.log.tsv")
    p.add_argument("--fils", type=int, default=6, help="téléchargements en parallèle")
    p.add_argument("--forcer", action="store_true", help="retélécharger même si présent")
    a = p.parse_args()

    index = a.index if a.index.is_absolute() else Path.cwd() / a.index
    sortie = a.sortie if a.sortie.is_absolute() else Path.cwd() / a.sortie
    meta = a.metadata if a.metadata.is_absolute() else Path.cwd() / a.metadata
    sortie.mkdir(parents=True, exist_ok=True)
    meta.mkdir(parents=True, exist_ok=True)
    ids = lire_index(index)
    debut = dt.datetime.now().astimezone()
    print(f"{len(ids)} modèles dans {index.name} -> {sortie}", flush=True)

    resultats = []
    with ThreadPoolExecutor(max_workers=a.fils) as pool:
        for n, r in enumerate(pool.map(lambda i: telecharger(i, sortie, a.forcer), ids), 1):
            resultats.append(r)
            if r[1] == "echec":
                print(f"  ECHEC {r[0]} : {r[4]}", flush=True)
            if n % 100 == 0 or n == len(ids):
                print(f"  {n}/{len(ids)}", flush=True)

    lignes = ["id\tfichier\toctets\tmd5\ttitre\tprovided_by_reactome\tdate_modified"]
    for id_modele, statut, octets, m, _ in resultats:
        if m is not None:
            titre = (m.get("title") or "").replace("\t", " ").replace("\n", " ")
            lignes.append(f"gomodel:{id_modele}\t{id_modele}.json\t{len(octets)}\t{md5(octets)}\t"
                          f"{titre}\t{vient_de_reactome(m)}\t{m.get('date_modified', '')}")
    (meta / "md5_modeles.tsv").write_text("\n".join(lignes) + "\n", encoding="utf-8")

    compte = {s: sum(r[1] == s for r in resultats) for s in ("telecharge", "deja_present", "echec")}
    echecs = [f"{r[0]} ({r[4]})" for r in resultats if r[1] == "echec"]
    journal = [
        "cle\tvaleur",
        f"date_telechargement\t{debut.isoformat(timespec='seconds')}",
        f"source\t{URL_MODELE}",
        f"index\t{index.name}",
        f"md5_index\t{md5(index.read_bytes())}",
        f"modeles_dans_index\t{len(ids)}",
        *(f"{k}\t{v}" for k, v in compte.items()),
        f"echecs_ids\t{', '.join(echecs)}",
    ]
    (meta / "telechargement.log.tsv").write_text("\n".join(journal) + "\n", encoding="utf-8")

    print(f"Bilan : {compte}", flush=True)
    return 1 if echecs else 0


if __name__ == "__main__":
    sys.exit(main())
