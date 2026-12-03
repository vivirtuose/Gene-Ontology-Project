"""Readers for every source format, behind one common interface.

Each reader returns tidy pandas DataFrames whose columns are documented in
the class docstring. No reader filters on biology except the taxon, which the
subject fixes (Homo sapiens only); every other choice is left to the callers
so that it can be read in config/pipeline.yaml.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from abc import ABC, abstractmethod
from pathlib import Path

import pandas as pd

GAF_COLUMNS = [
    "db", "db_object_id", "symbol", "qualifier", "go_id", "references",
    "evidence_code", "with_from", "aspect", "db_object_name", "synonyms",
    "db_object_type", "taxon", "date", "assigned_by", "annotation_extension",
    "gene_product_form_id",
]


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


class SourceReader(ABC):
    """Common interface: a reader knows its files and returns DataFrames."""

    source_id: str = ""

    def __init__(self, *paths: str | Path) -> None:
        self.paths = [Path(p) for p in paths]
        for p in self.paths:
            if not p.exists():
                raise FileNotFoundError(f"{self.source_id}: missing input {p}")

    @abstractmethod
    def read(self) -> pd.DataFrame | dict[str, pd.DataFrame]:
        ...


# --------------------------------------------------------------------------- GAF
class GafReader(SourceReader):
    """GAF 2.2 -> one row per line, 17 GAF columns + provenance columns.

    Added columns: source_file, line_no (1-based line in the file, comments
    included, hence a stable identifier), header (dict of `!key: value`).
    """

    source_id = "gaf"

    def __init__(self, path: str | Path, label: str, taxon: str | None = "taxon:9606") -> None:
        super().__init__(path)
        self.label = label
        self.taxon = taxon
        self.header: dict[str, str] = {}

    def read(self) -> pd.DataFrame:
        rows, line_nos = [], []
        with _open_text(self.paths[0]) as fh:
            for i, line in enumerate(fh, 1):
                if line.startswith("!"):
                    if ":" in line:
                        k, v = line[1:].split(":", 1)
                        self.header.setdefault(k.strip(), v.strip())
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 17:
                    raise ValueError(f"{self.paths[0]}:{i}: {len(fields)} columns, 17 expected")
                rows.append(fields)
                line_nos.append(i)
        df = pd.DataFrame(rows, columns=GAF_COLUMNS)
        df.insert(0, "line_no", line_nos)
        df.insert(0, "source_file", self.label)
        if self.taxon:
            # first taxon of the column is the annotated organism; a second one,
            # when present, is the interacting organism (GAF 2.2 spec)
            df = df[df["taxon"].str.split("|").str[0] == self.taxon]
        return df.reset_index(drop=True)


# ---------------------------------------------------------------------- Reactome
class ReactomeReader(SourceReader):
    """Reactome flat files.

    read() returns:
      pathways      : pathway_id, pathway_name, species
      relations     : parent_id, child_id
      members       : uniprot, pathway_id, pathway_name, evidence, level
                      (level = 'lowest' or 'all_levels')
      pathways2go   : pathway_id, go_id  (optional file)
    Only Homo sapiens rows (R-HSA-*) are kept.
    """

    source_id = "reactome"

    def __init__(self, pathways: Path, relation: Path, lowest: Path, all_levels: Path,
                 pathways2go: Path | None = None) -> None:
        files = [pathways, relation, lowest, all_levels] + ([pathways2go] if pathways2go else [])
        super().__init__(*files)
        self.pathways2go = pathways2go

    @staticmethod
    def _read_tsv(path: Path, names: list[str]) -> pd.DataFrame:
        return pd.read_csv(path, sep="\t", header=None, names=names, dtype=str,
                           keep_default_na=False, quoting=csv.QUOTE_NONE)

    def read(self) -> dict[str, pd.DataFrame]:
        pw = self._read_tsv(self.paths[0], ["pathway_id", "pathway_name", "species"])
        pw = pw[pw["species"] == "Homo sapiens"].reset_index(drop=True)
        rel = self._read_tsv(self.paths[1], ["parent_id", "child_id"])
        rel = rel[rel["parent_id"].str.startswith("R-HSA-")].reset_index(drop=True)
        cols = ["uniprot", "pathway_id", "url", "pathway_name", "evidence", "species"]
        members = []
        for path, level in [(self.paths[2], "lowest"), (self.paths[3], "all_levels")]:
            m = self._read_tsv(path, cols)
            m = m[m["species"] == "Homo sapiens"].drop(columns=["url", "species"])
            # isoform accessions (P12345-2) are kept apart; joins use the canonical accession
            m.insert(1, "uniprot_isoform", m["uniprot"].where(m["uniprot"].str.contains("-"), ""))
            m["uniprot"] = m["uniprot"].str.split("-").str[0]
            m["level"] = level
            members.append(m)
        out = {"pathways": pw, "relations": rel,
               "members": pd.concat(members, ignore_index=True)}
        if self.pathways2go is not None:
            p2g = pd.read_csv(self.pathways2go, sep="\t", dtype=str, keep_default_na=False,
                              quoting=csv.QUOTE_NONE)
            # header of release 98: Identifier, Name, GO_Term
            expected = ["Identifier", "Name", "GO_Term"]
            if list(p2g.columns[:3]) != expected:
                raise ValueError(f"Pathways2GoTerms header {list(p2g.columns)} != {expected}")
            out["pathways2go"] = (p2g[["Identifier", "GO_Term"]]
                                  .rename(columns={"Identifier": "pathway_id", "GO_Term": "go_id"}))
        return out


# ----------------------------------------------------------------------- PANTHER
class PantherReader(SourceReader):
    """PANTHER sequence classification file (11 columns, no header).

    read() returns:
      proteins : uniprot, symbol, hgnc, panther_subfamily, panther_family,
                 family_name, subfamily_name, protein_class
      goslim   : uniprot, aspect (P/F/C), go_id, go_name   (PANTHER GO-slim)
      pathways : uniprot, panther_pathway_id, pathway_name, component_id,
                 component_name
    """

    source_id = "panther"
    COLUMNS = ["gene_id", "uniprot", "symbol", "panther_subfamily", "family_name",
               "subfamily_name", "goslim_mf", "goslim_bp", "goslim_cc",
               "protein_class", "pathways"]

    def read(self) -> dict[str, pd.DataFrame]:
        df = pd.read_csv(self.paths[0], sep="\t", header=None, names=self.COLUMNS,
                         dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE)
        df["hgnc"] = df["gene_id"].str.extract(r"HGNC=(\d+)", expand=False).fillna("")
        df["panther_family"] = df["panther_subfamily"].str.split(":").str[0]
        proteins = df[["uniprot", "symbol", "hgnc", "panther_subfamily", "panther_family",
                       "family_name", "subfamily_name", "protein_class"]]

        goslim = []
        for col, aspect in [("goslim_bp", "P"), ("goslim_mf", "F"), ("goslim_cc", "C")]:
            s = df[["uniprot", col]].assign(item=df[col].str.split(";")).explode("item")
            s = s[s["item"].fillna("") != ""]
            if s.empty:  # a column can be empty for every protein of a file
                continue
            parts = s["item"].str.extract(r"^(?P<go_name>.*)#(?P<go_id>GO:\d{7})$")
            if parts["go_id"].isna().any():
                raise ValueError(f"unparsed PANTHER GO-slim entries in {col}")
            goslim.append(pd.DataFrame({"uniprot": s["uniprot"], "aspect": aspect,
                                        "go_id": parts["go_id"], "go_name": parts["go_name"]}))
        goslim_df = pd.concat(goslim, ignore_index=True)

        p = df[["uniprot", "pathways"]].assign(item=df["pathways"].str.split(";")).explode("item")
        p = p[p["item"].fillna("") != ""]
        pat = r"^(?P<pathway_name>.*)#(?P<panther_pathway_id>P\d+)>(?P<component_name>.*)#(?P<component_id>[A-Z]\d+)$"
        parsed = p["item"].str.extract(pat)
        if parsed["panther_pathway_id"].isna().any():
            bad = p.loc[parsed["panther_pathway_id"].isna(), "item"].head(3).tolist()
            raise ValueError(f"unparsed PANTHER pathway entries, e.g. {bad}")
        pathways = pd.concat([p[["uniprot"]], parsed], axis=1).reset_index(drop=True)
        return {"proteins": proteins.reset_index(drop=True), "goslim": goslim_df,
                "pathways": pathways}


# ------------------------------------------------------------------------ GO-CAM
class GoCamReader(SourceReader):
    """GO-CAM models in the gocam-py JSON serialisation (one file per model).

    read() returns:
      models     : model_id, title, taxon, status, date_modified, provided_by,
                   n_activities, comments
      assertions : model_id, activity_id, gene (enabling molecule, complex
                   members expanded), via_complex, aspect, go_id, relation,
                   eco, reference, provided_by
    Each GO term attached to an activity (molecular_function, part_of,
    occurs_in) becomes one assertion per (gene, evidence).
    """

    source_id = "gocam"
    SLOTS = {"molecular_function": "F", "part_of": "P", "occurs_in": "C"}

    def __init__(self, json_dir: str | Path) -> None:
        super().__init__(json_dir)
        self.files = sorted(Path(json_dir).glob("*.json"))

    @staticmethod
    def _provided_by(obj: dict) -> str:
        out = set()
        for prov in obj.get("provenances") or []:
            out.update(prov.get("provided_by") or [])
        return "|".join(sorted(out))

    @staticmethod
    def _evidence(assoc: dict) -> list[tuple[str, str, str]]:
        ev = []
        for e in assoc.get("evidence") or []:
            pb = GoCamReader._provided_by(e)
            ev.append((e.get("term", ""), e.get("reference", ""), pb))
        return ev or [("", "", GoCamReader._provided_by(assoc))]

    def read(self) -> dict[str, pd.DataFrame]:
        models, assertions = [], []
        for f in self.files:
            with open(f, encoding="utf-8") as fh:
                m = json.load(fh)
            mid = m.get("id", "")
            models.append({
                "model_id": mid, "title": m.get("title", ""), "taxon": m.get("taxon", ""),
                "status": m.get("status", ""), "date_modified": m.get("date_modified", ""),
                "provided_by": self._provided_by(m),
                "n_activities": len(m.get("activities") or []),
                "comments": " || ".join(m.get("comments") or []),
            })
            for act in m.get("activities") or []:
                eb = act.get("enabled_by") or {}
                genes = [(eb.get("term", ""), "")]
                if eb.get("has_part"):
                    genes = [(hp.get("term", ""), eb.get("term", "")) for hp in eb["has_part"]]
                for slot, aspect in self.SLOTS.items():
                    assoc = act.get(slot)
                    if not assoc or not assoc.get("term"):
                        continue
                    for gene, complex_id in genes:
                        for eco, ref, pb in self._evidence(assoc):
                            assertions.append({
                                "model_id": mid, "activity_id": act.get("id", ""),
                                "gene": gene, "via_complex": complex_id, "aspect": aspect,
                                "go_id": assoc["term"], "relation": slot,
                                "eco": eco, "reference": ref, "provided_by": pb,
                            })
        return {"models": pd.DataFrame(models), "assertions": pd.DataFrame(assertions)}


# ---------------------------------------------------------------------- PathBank
class PathBankReader(SourceReader):
    """PathBank CSV exports (pathways + all proteins); human rows only.

    read() returns:
      pathways : pathway_id, smpdb_id, pathway_name, subject, description
      members  : uniprot, pathway_id, pathway_name, subject, protein_name, gene_name
    Column names are matched case-insensitively so that small header changes
    between PathBank releases fail loudly instead of silently.
    """

    source_id = "pathbank"

    @staticmethod
    def _col(df: pd.DataFrame, *candidates: str) -> str:
        norm = {re.sub(r"[^a-z]", "", c.lower()): c for c in df.columns}
        for cand in candidates:
            key = re.sub(r"[^a-z]", "", cand.lower())
            if key in norm:
                return norm[key]
        raise KeyError(f"none of {candidates} in PathBank columns {list(df.columns)}")

    def read(self) -> dict[str, pd.DataFrame]:
        pw = pd.read_csv(self.paths[0], dtype=str, keep_default_na=False)
        pathways = pd.DataFrame({
            "pathway_id": pw[self._col(pw, "PW ID", "PathBank ID")],
            "smpdb_id": pw[self._col(pw, "SMPDB ID")],
            "pathway_name": pw[self._col(pw, "Name", "Pathway Name")],
            "subject": pw[self._col(pw, "Subject", "Pathway Subject")],
            "description": pw[self._col(pw, "Description")],
        })
        members = []
        for chunk in pd.read_csv(self.paths[1], dtype=str, keep_default_na=False,
                                 chunksize=500_000):
            sp = chunk[self._col(chunk, "Species")]
            chunk = chunk[sp == "Homo sapiens"]
            members.append(pd.DataFrame({
                "uniprot": chunk[self._col(chunk, "Uniprot ID")],
                "pathway_id": chunk[self._col(chunk, "PathBank ID", "PW ID")],
                "pathway_name": chunk[self._col(chunk, "Pathway Name", "Name")],
                "subject": chunk[self._col(chunk, "Pathway Subject", "Subject")],
                "protein_name": chunk[self._col(chunk, "Protein Name")],
                "gene_name": chunk[self._col(chunk, "Gene Name")],
            }))
        m = pd.concat(members, ignore_index=True)
        m = m[m["uniprot"] != ""].drop_duplicates()
        return {"pathways": pathways, "members": m.reset_index(drop=True)}
