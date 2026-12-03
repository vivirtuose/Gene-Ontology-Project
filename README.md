# Gene-Ontology-Project
Projet PRG 2 : Data Leakage

« Une preuve ou deux ? Circularité entre la Gene Ontology et les banques de
pathways dans l'analyse d'enrichissement » (sujet : `doc/Sujet (FR).pdf`).

## Documents

- `doc/compte_rendu_sujet.md` : objectifs, moyens et vérification des
  mécanismes de dérivation sur nos versions de fichiers.
- `doc/preparation_donnees.md` : inventaire des sources, tables 2D, graphe RDF
  3D, exemples de requêtes SPARQL, analyse exploratoire.
- `results/eda/EDA_summary.md` : résultats de l'analyse exploratoire.

## Arborescence

```
config/          paramètres (sources, pipeline) en YAML
data/            fichiers sources figés + MANIFEST.tsv (md5, sha256, versions)
data/processed/  tables 2D (TSV.gz), classeur Excel, graphe RDF (N-Triples)
src/godata/      lecteurs de formats, ontologie, tables, ProvenanceGraph
scripts/         download_data, build_tables, build_spreadsheet, build_rdf,
                 run_sparql, eda_2d
queries/         requêtes SPARQL d'exemple (q01 à q12)
results/         sorties des requêtes et de l'analyse exploratoire
tests/           tests unitaires (pytest)
```

## Reproduire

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

PathBank doit être téléchargé à la main (voir `doc/preparation_donnees.md`, §1).

## Explorer le graphe dans le navigateur

Interface SPARQL web (YASGUI) servie par le CLI Oxigraph, même version que
pyoxigraph, dans un environnement à part (`.tools/`, ignoré par Git) :

```powershell
.venv\Scripts\python -m venv .tools\oxigraph
.tools\oxigraph\Scripts\python -m pip install oxigraph==0.5.13
.tools\oxigraph\Scripts\oxigraph serve-read-only --location data\processed\oxigraph_store --bind localhost:7878 --union-default-graph --timeout-s 600
```

Puis ouvrir http://localhost:7878. Les préfixes sont dans
`data/processed/sparql_prefixes.rq` ; les requêtes de `queries/` s'y collent
après eux.
