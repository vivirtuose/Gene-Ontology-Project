"""Build the RDF provenance graph (Oxigraph store + N-Triples dump).

    python -I scripts/build_rdf.py [--config config/pipeline.yaml] [--force]

Needs the TSV tables of scripts/build_tables.py. The store directory is
refused if it is not empty, unless --force is given (then it is deleted first).
"""

import argparse
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from godata.graph import ProvenanceGraph  # noqa: E402
from godata.tables import Sources, load_yaml  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=ROOT / "config" / "pipeline.yaml", type=Path)
    ap.add_argument("--force", action="store_true", help="delete an existing store first")
    args = ap.parse_args()
    cfg = load_yaml(args.config)
    store_dir = ROOT / cfg["rdf"]["store_dir"]
    if args.force and store_dir.exists():
        shutil.rmtree(store_dir)
    obo = Sources(load_yaml(ROOT / cfg["sources_config"])).path("go_basic")
    graph = ProvenanceGraph(ROOT / cfg["output_dir"], obo, cfg["rdf"]["base_iri"],
                            cfg["aspects_graph"])
    t0 = time.time()
    graph.build(store_dir, ROOT / cfg["rdf"]["ntriples"])
    print(f"{graph.n_triples:,} triples in {time.time() - t0:.0f} s -> {store_dir.relative_to(ROOT)}")
    (ROOT / cfg["output_dir"] / "sparql_prefixes.rq").write_text(graph.sparql_prefix_block(),
                                                                 encoding="utf-8")


if __name__ == "__main__":
    main()
