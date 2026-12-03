"""Run SPARQL queries against the Oxigraph provenance store.

    python -I scripts/run_sparql.py                    # every queries/*.rq
    python -I scripts/run_sparql.py queries/q02_*.rq   # selected files

The PREFIX block (dl:, obo:, rdfs:, up:, reactome: ...) is prepended
automatically. Results go to results/sparql/<query>.tsv with a log of row
counts and run times in results/sparql/run_log.tsv.
"""

import argparse
import csv
import sys
import time
from pathlib import Path

import pyoxigraph as ox

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from godata.tables import load_yaml  # noqa: E402


def term_value(term) -> str:
    if term is None:
        return ""
    return term.value


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("queries", nargs="*", type=Path)
    ap.add_argument("--config", default=ROOT / "config" / "pipeline.yaml", type=Path)
    ap.add_argument("--out", default=ROOT / "results" / "sparql", type=Path)
    args = ap.parse_args()
    cfg = load_yaml(args.config)
    store = ox.Store.read_only(str(ROOT / cfg["rdf"]["store_dir"]))
    prefixes = (ROOT / cfg["output_dir"] / "sparql_prefixes.rq").read_text(encoding="utf-8")
    files = args.queries or sorted((ROOT / "queries").glob("*.rq"))
    args.out.mkdir(parents=True, exist_ok=True)
    log = [("query", "n_rows", "seconds")]
    for f in files:
        t0 = time.time()
        res = store.query(prefixes + f.read_text(encoding="utf-8"))
        names = [v.value for v in res.variables]
        out = args.out / (f.stem + ".tsv")
        n = 0
        with open(out, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(names)
            for sol in res:
                w.writerow([term_value(sol[v]) for v in names])
                n += 1
        dt = time.time() - t0
        log.append((f.stem, str(n), f"{dt:.1f}"))
        print(f"{f.stem}: {n} rows in {dt:.1f} s", flush=True)
    if not args.queries:
        with open(args.out / "run_log.tsv", "w", newline="", encoding="utf-8") as fh:
            csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(log)


if __name__ == "__main__":
    main()
