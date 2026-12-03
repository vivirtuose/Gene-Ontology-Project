"""Build the merged 2D tables (TSV) from the raw sources.

    python -I scripts/build_tables.py [--config config/pipeline.yaml]

Outputs go to data/processed/ (see config/pipeline.yaml): one gzipped TSV per
table plus build_log.txt. Run scripts/build_spreadsheet.py afterwards for the
Excel view.
"""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from godata.tables import ProvenanceTables  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=ROOT / "config" / "pipeline.yaml", type=Path)
    args = ap.parse_args()
    ProvenanceTables(args.config).run()


if __name__ == "__main__":
    main()
