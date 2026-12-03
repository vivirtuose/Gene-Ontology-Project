"""Write the Excel view of the merged 2D tables (one sheet per table).

    python -I scripts/build_spreadsheet.py [--config config/pipeline.yaml]

The workbook is a read-only view of data/processed/*.tsv.gz, which remain the
reference. Annotation and GO-term sheets are limited to the aspects listed in
`aspects_spreadsheet` (BP by default) so that every sheet fits Excel's row
limit; PANTHER GO-slim (485k rows) stays in TSV only.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.utils import get_column_letter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from godata.tables import load_yaml  # noqa: E402

SHEETS = [
    # (sheet name, table, row filter, description)
    ("gene_products", "gene_products", None,
     "One row per gene product (UniProtKB, RNAcentral, ComplexPortal id): GOA counts per "
     "aspect, BP counts per evidence group, PANTHER family, number of Reactome / PANTHER / "
     "PathBank pathways and GO-CAM models."),
    ("annotations_BP", "annotations", "aspect",
     "One row per GAF line (GOA human + Reactome GAF, human only), Biological Process. "
     "annotation_id = file:line. Derived columns: evidence_group, reference types, PANTHER "
     "node in With/From, GO term name/depth/level-1 branches, overlap between the two GAFs, "
     "GO-CAM matches, Reactome reference checks, gene-level pathway membership."),
    ("go_terms_BP", "go_terms", "aspect",
     "GO terms of the aspect(s): name, obsolete flag, depth, number of ancestors, level-1 "
     "branches, flags for the branches listed in config/pipeline.yaml."),
    ("pathways", "pathways", None,
     "Reactome (human) and PANTHER pathways (PathBank when present): name, parents and "
     "top-level pathway (Reactome), size, GO cross-references (Reactome Pathways2GoTerms)."),
    ("pathway_membership", "pathway_membership", None,
     "Protein -> lowest-level pathway (Reactome UniProt2Reactome, PANTHER, PathBank). "
     "Reactome sub-pathway propagation is in the 'pathways' sheet hierarchy and in the RDF graph."),
    ("gocam_models", "gocam_models", None,
     "Human GO-CAM production models; ids gomodel:R-HSA-* are imported from Reactome."),
    ("gocam_assertions", "gocam_assertions", None,
     "One row per (model, activity, gene, GO term, evidence) extracted from the GO-CAM JSON; "
     "ECO evidence mapped to GO codes with gaf-eco-mapping.txt."),
]

HEADER_FONT = Font(bold=True, color="FFFFFF")
HEADER_FILL = PatternFill("solid", fgColor="2A78D6")


def header_row(ws, names):
    row = []
    for n in names:
        c = WriteOnlyCell(ws, value=n)
        c.font, c.fill = HEADER_FONT, HEADER_FILL
        c.alignment = Alignment(vertical="center")
        row.append(c)
    return row


def clean(v):
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return None
    if isinstance(v, str):
        # Excel forbids ASCII control characters (some GO-CAM comments hold them);
        # they are removed in the workbook only, the TSV keeps the raw text
        v = ILLEGAL_CHARACTERS_RE.sub("", v)
        if v[:1] in "=+-@":
            return "'" + v  # never let a cell be read as a formula
    return v


def typed(df: pd.DataFrame) -> pd.DataFrame:
    """Store fully numeric columns as numbers (sortable in Excel); ids stay text."""
    df = df.copy()
    for c in df.columns:
        if c.endswith("_id") or c in {"date", "db_object_id", "uniprot", "line_no", "symbol"}:
            continue
        nonempty = df[c][df[c] != ""]
        if nonempty.empty:
            continue
        num = pd.to_numeric(nonempty, errors="coerce")
        if num.notna().all():
            col = pd.Series("", index=df.index, dtype=object)
            col[nonempty.index] = num.tolist()
            df[c] = col
    return df


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=ROOT / "config" / "pipeline.yaml", type=Path)
    args = ap.parse_args()
    cfg = load_yaml(args.config)
    inp = ROOT / cfg["output_dir"]
    aspects = set(cfg["aspects_spreadsheet"])
    limit = cfg["spreadsheet"]["max_rows_per_sheet"]
    out = ROOT / cfg["spreadsheet"]["path"]

    wb = Workbook(write_only=True)
    readme = wb.create_sheet("README")
    readme.append(header_row(readme, ["sheet", "rows", "description"]))
    manifest = pd.read_csv(ROOT / "data" / "MANIFEST.tsv", sep="\t", dtype=str,
                           keep_default_na=False)
    summary = []
    frames = {}
    for sheet, table, filt, desc in SHEETS:
        df = pd.read_csv(inp / f"{table}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        if filt == "aspect":
            df = df[df["aspect"].isin(aspects)]
        df = typed(df)
        if len(df) > limit:
            raise ValueError(f"{sheet}: {len(df):,} rows exceed the Excel limit {limit:,}")
        frames[sheet] = df
        summary.append((sheet, len(df), desc))
    for row in summary:
        readme.append(list(row))
    readme.append([])
    readme.append(["Source of truth", "", "data/processed/*.tsv.gz (scripts/build_tables.py); "
                   "this workbook is generated by scripts/build_spreadsheet.py."])
    readme.append(["Booleans", "", "True / False as text, as in the TSV files."])
    readme.append(["Text cleaning", "", "ASCII control characters (forbidden by Excel) are "
                   "removed from cells; a leading = + - @ is escaped with a quote."])
    readme.append(["Aspects in annotation sheets", "", ", ".join(sorted(aspects))])

    ms = wb.create_sheet("MANIFEST")
    ms.append(header_row(ms, list(manifest.columns)))
    for r in manifest.itertuples(index=False):
        ms.append([clean(v) for v in r])

    for sheet, df in frames.items():
        ws = wb.create_sheet(sheet)
        ws.freeze_panes = "B2"
        ws.auto_filter.ref = f"A1:{get_column_letter(df.shape[1])}{len(df) + 1}"
        ws.append(header_row(ws, list(df.columns)))
        for r in df.itertuples(index=False):
            ws.append([None if (isinstance(v, str) and v == "") else clean(v) for v in r])
        print(f"{sheet}: {len(df):,} rows", flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out)
    print(f"wrote {out.relative_to(ROOT)} ({out.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
