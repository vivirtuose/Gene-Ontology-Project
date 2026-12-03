"""Merge the raw source files into clean 2D tables, in one self-contained script.

    python -I scripts/merge_simple.py

Reads the frozen files in data/ (GOA human GAF, Reactome GAF, go-basic,
Reactome flat files, PANTHER classification, GO-CAM JSON) and writes three
tables to data/processed/simple/:

    annotations_bp.tsv.gz      one row per Biological Process line of the two
                               GAFs (human), with GO-term, gene and provenance
                               columns added
    genes.tsv.gz               one row per gene product
    pathway_membership.tsv.gz  one row per (resource, protein, pathway); Reactome
                               rows cover every level of the hierarchy, `direct`
                               marks the lowest level

Every merge is many-to-one and checked (validate="many_to_one" and an
unchanged row count), so a join never duplicates an annotation. Multi-valued
fields (references, With/From) are tested value by value, then brought back
to one row per annotation. All settings are the constants below; no YAML,
no JSON. This is a simplified, stand-alone version of scripts/build_tables.py.
"""

import csv
import gzip
import json
import re
from pathlib import Path

import pandas as pd

# ----------------------------------------------------------------- settings
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = DATA / "processed" / "simple"

GOA_GAF = DATA / "HUMAN-uniprot.gaf.gz"
REACTOME_GAF = DATA / "gene_association.reactome.gz"
GO_OBO = DATA / "go-basic.obo"
REACTOME_PATHWAYS = DATA / "ReactomePathways.txt"
REACTOME_LOWEST = DATA / "reactome" / "UniProt2Reactome.txt"
REACTOME_ALL_LEVELS = DATA / "reactome" / "UniProt2Reactome_All_Levels.txt"
PANTHER = DATA / "PTHR19.0_human.txt"
GOCAM_DIR = DATA / "go-cams" / "json"

TAXON = "taxon:9606"          # GAF column 13
GOCAM_TAXON = "NCBITaxon:9606"
ASPECT = "P"                  # Biological Process only (subject scope)

EVIDENCE_GROUP = {
    **dict.fromkeys(["EXP", "IDA", "IPI", "IMP", "IGI", "IEP"], "experimental"),
    **dict.fromkeys(["HTP", "HDA", "HMP", "HGI", "HEP"], "high_throughput"),
    **dict.fromkeys(["IBA", "IBD", "IKR", "IRD"], "phylogenetic"),
    **dict.fromkeys(["ISS", "ISO", "ISA", "ISM", "IGC", "RCA"], "computational"),
    **dict.fromkeys(["TAS", "NAS"], "author_statement"),
    **dict.fromkeys(["IC", "ND"], "curator_statement"),
    "IEA": "electronic",
}
BRANCHES = {"GO:0006281": "branch_DNA_repair", "GO:0050896": "branch_response_to_stimulus"}

GAF_COLUMNS = ["db", "db_object_id", "symbol", "qualifier", "go_id", "references",
               "evidence_code", "with_from", "aspect", "db_object_name", "synonyms",
               "db_object_type", "taxon", "date", "assigned_by", "annotation_extension",
               "gene_product_form_id"]


def read_tsv(path: Path, names: list[str]) -> pd.DataFrame:
    """Headerless tab file read as text: empty cells stay "", nothing becomes NaN."""
    return pd.read_csv(path, sep="\t", header=None, names=names, dtype=str,
                       keep_default_na=False, quoting=csv.QUOTE_NONE)


def normalise_ref(ref: str) -> str:
    """Files write REACTOME: or Reactome:; use one spelling so that keys match."""
    ref = ref.strip()
    return "Reactome:" + ref.split(":", 1)[1] if ref.upper().startswith("REACTOME:") else ref


def checked_merge(left: pd.DataFrame, right: pd.DataFrame, on) -> pd.DataFrame:
    """Left join that must not add rows: the key has to be unique on the right."""
    out = left.merge(right, on=on, how="left", validate="many_to_one")
    assert len(out) == len(left), f"merge on {on} changed the row count"
    return out


def any_value_in(df: pd.DataFrame, column: str, keys: set, key_of) -> pd.Series:
    """True for a row when at least one '|'-separated value of `column` gives a key in `keys`.

    The column is exploded (one row per value), each value is tested, and the
    result is folded back to one boolean per original row with groupby(level=0).
    """
    cols = [c for c in ("db_object_id", "go_id") if c in df.columns]
    ex = df[cols].assign(val=df[column].str.split("|")).explode("val")
    hit = pd.Series([key_of(row) in keys for row in ex.itertuples(index=False)], index=ex.index)
    return hit.groupby(level=0).any().reindex(df.index, fill_value=False)


# ------------------------------------------------------------------ readers
def read_gaf(path: Path, label: str) -> pd.DataFrame:
    """GAF 2.2 lines of the human taxon and of ASPECT, with a stable id file:line."""
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        for line_no, line in enumerate(fh, 1):
            if line.startswith("!"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) != 17:
                raise ValueError(f"{path.name}:{line_no}: {len(f)} columns, 17 expected")
            # the first taxon is the annotated organism (a second one is an interacting one)
            if f[12].split("|")[0] == TAXON and f[8] == ASPECT:
                rows.append([f"{label}:{line_no}", label] + f)
    return pd.DataFrame(rows, columns=["annotation_id", "source_file"] + GAF_COLUMNS)


def read_go(path: Path) -> tuple[dict, dict]:
    """go-basic.obo -> {id: term} and {alt_id: id}. Parents = is_a + part_of."""
    terms, alt, cur = {}, {}, None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                cur = {"parents": [], "obsolete": False} if line == "[Term]" else None
                continue
            if cur is None or ": " not in line:
                continue
            key, val = line.split(": ", 1)
            if key == "id":
                cur["id"] = val
                terms[val] = cur
            elif key == "name":
                cur["name"] = val
            elif key == "is_obsolete":
                cur["obsolete"] = val == "true"
            elif key == "alt_id":
                alt[val] = cur["id"]
            elif key == "is_a":
                cur["parents"].append(val.split(" ")[0])
            elif key == "relationship" and val.startswith("part_of "):
                cur["parents"].append(val.split(" ")[1])
    return terms, alt


def go_term_table(terms: dict, go_ids) -> pd.DataFrame:
    """One row per GO id used: name, obsolete flag, depth, branch flags."""
    depth_memo, anc_memo = {}, {}

    def parents(t):
        return [p for p in terms[t]["parents"] if p in terms]

    def depth(t):  # longest is_a / part_of path to the root
        if t not in depth_memo:
            ps = parents(t)
            depth_memo[t] = 1 + max(depth(p) for p in ps) if ps else 0
        return depth_memo[t]

    def ancestors(t):  # the term itself included
        if t not in anc_memo:
            anc_memo[t] = frozenset({t}).union(*(ancestors(p) for p in parents(t)))
        return anc_memo[t]

    rows = []
    for g in sorted(set(go_ids)):
        if g not in terms:
            rows.append({"go_id": g, "go_name": "", "is_obsolete": pd.NA, "depth": pd.NA})
            continue
        t = terms[g]
        row = {"go_id": g, "go_name": t.get("name", ""), "is_obsolete": t["obsolete"],
               "depth": pd.NA if t["obsolete"] else depth(g)}
        for gid, col in BRANCHES.items():
            row[col] = gid in ancestors(g)
        rows.append(row)
    return pd.DataFrame(rows)


def read_reactome() -> pd.DataFrame:
    """Human Reactome membership at every level; `direct` = lowest-level pathway."""
    names = read_tsv(REACTOME_PATHWAYS, ["pathway_id", "pathway_name", "species"])
    names = names[names["species"] == "Homo sapiens"][["pathway_id", "pathway_name"]]
    cols = ["uniprot", "pathway_id", "url", "pathway_name", "evidence", "species"]

    def members(path):
        m = read_tsv(path, cols)
        m = m[m["species"] == "Homo sapiens"].copy()
        m["uniprot"] = m["uniprot"].str.split("-").str[0]  # isoform -> canonical accession
        return m[["uniprot", "pathway_id"]].drop_duplicates()

    allv, low = members(REACTOME_ALL_LEVELS), members(REACTOME_LOWEST)
    low_keys = set(zip(low["uniprot"], low["pathway_id"]))
    allv["direct"] = [k in low_keys for k in zip(allv["uniprot"], allv["pathway_id"])]
    allv = checked_merge(allv, names, "pathway_id")
    return allv.assign(resource="Reactome")


def read_panther() -> tuple[pd.DataFrame, pd.DataFrame]:
    """PANTHER classification -> (one row per protein, protein-pathway membership)."""
    cols = ["gene_id", "uniprot", "symbol", "panther_subfamily", "family_name",
            "subfamily_name", "goslim_mf", "goslim_bp", "goslim_cc", "protein_class",
            "pathways"]
    p = read_tsv(PANTHER, cols)
    p["panther_family"] = p["panther_subfamily"].str.split(":").str[0]
    fam = p.drop_duplicates("uniprot")[["uniprot", "panther_family", "panther_subfamily",
                                        "family_name"]]
    pw = p[["uniprot", "pathways"]].assign(item=p["pathways"].str.split(";")).explode("item")
    pw = pw[pw["item"] != ""]
    # item = "<pathway name>#P00001><component name>#P00002"
    parsed = pw["item"].str.extract(r"^(?P<pathway_name>[^#]*)#(?P<pathway_id>P\d+)>")
    if parsed["pathway_id"].isna().any():
        raise ValueError("unparsed PANTHER pathway entries")
    members = (pd.concat([pw[["uniprot"]], parsed], axis=1).drop_duplicates()
               .assign(resource="PANTHER", direct=True))
    return fam, members


def read_gocam(alt: dict) -> pd.DataFrame:
    """Human GO-CAM models -> one row per (model, protein, GO term, reference).

    Terms of the three activity slots are kept: the merge on (gene, term) then
    retains only those equal to a BP annotation's term (a few models put a BP
    term in occurs_in, so part_of alone would miss them).
    """
    rows = []
    for f in sorted(GOCAM_DIR.glob("*.json")):
        m = json.loads(f.read_text(encoding="utf-8"))
        if m.get("taxon") != GOCAM_TAXON:
            continue
        for act in m.get("activities") or []:
            eb = act.get("enabled_by") or {}
            # a complex enables the activity through each of its members
            genes = [hp.get("term", "") for hp in eb.get("has_part") or []] or [eb.get("term", "")]
            for slot in ("molecular_function", "part_of", "occurs_in"):
                assoc = act.get(slot) or {}
                if not assoc.get("term"):
                    continue
                term = alt.get(assoc["term"], assoc["term"])
                refs = [e.get("reference", "") for e in assoc.get("evidence") or []] or [""]
                for g in genes:
                    if g.startswith("UniProtKB:"):
                        u = g.split(":", 1)[1].split("-")[0]
                        rows.extend((m["id"], u, term, normalise_ref(r)) for r in refs)
    g = pd.DataFrame(rows, columns=["model_id", "uniprot", "go_id", "reference"])
    g["reactome_import"] = g["model_id"].str.startswith("gomodel:R-HSA-")
    return g


# ------------------------------------------------------------------- merge
def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    print("reading files ...", flush=True)
    terms, alt = read_go(GO_OBO)
    ann = pd.concat([read_gaf(GOA_GAF, "goa_human"), read_gaf(REACTOME_GAF, "reactome_gaf")],
                    ignore_index=True)
    reactome = read_reactome()
    panther_fam, panther_pw = read_panther()
    gocam = read_gocam(alt)
    print(f"  {len(ann):,} BP lines, {len(reactome):,} Reactome memberships, "
          f"{len(panther_pw):,} PANTHER memberships, {len(gocam):,} GO-CAM rows")

    # 1. clean keys and raw-field parsing, row by row (no join yet)
    ann["negated"] = ann["qualifier"].str.startswith("NOT")
    ann["go_id_raw"] = ann["go_id"]
    ann["go_id"] = ann["go_id"].map(lambda g: alt.get(g, g))        # alt_id -> main id
    ann["references"] = ann["references"].map(
        lambda s: "|".join(normalise_ref(r) for r in s.split("|")))
    ann["evidence_group"] = ann["evidence_code"].map(EVIDENCE_GROUP).fillna("unknown")
    ann["ref_pmid"] = ann["references"].str.findall(r"PMID:\d+").str.join("|")
    ann["ref_reactome"] = ann["references"].str.findall(r"Reactome:R-HSA-\d+").str.join("|")
    ann["panther_node"] = ann["with_from"].str.findall(r"PANTHER:PTN\d+").str.join("|")

    # 2. GO term attributes: go_terms is unique on go_id -> many-to-one
    ann = checked_merge(ann, go_term_table(terms, ann["go_id"]), "go_id")

    # 3. overlap between the two GAFs, on (gene, term, reference)
    def triple(r):
        return (r.db_object_id, r.go_id, r.val)

    def triples(d):
        ex = d.assign(val=d["references"].str.split("|")).explode("val")
        return set(zip(ex["db_object_id"], ex["go_id"], ex["val"]))

    goa, rg = ann["source_file"] == "goa_human", ann["source_file"] == "reactome_gaf"
    ann["also_in_reactome_gaf"] = rg | any_value_in(ann, "references", triples(ann[rg]), triple)
    ann["also_in_goa"] = goa | any_value_in(
        ann, "references", triples(ann[goa & (ann["assigned_by"] == "Reactome")]), triple)

    # 4. cited Reactome object: is it a pathway, and is the gene a member (any level)?
    pathways = set(reactome["pathway_id"])
    member = set(zip(reactome["uniprot"], reactome["pathway_id"]))
    stripped = ann["ref_reactome"].str.replace("Reactome:", "", regex=False)
    tmp = ann[["db_object_id"]].assign(ref=stripped)
    ann["ref_reactome_is_pathway"] = any_value_in(tmp, "ref", pathways, lambda r: r.val)
    ann["gene_in_cited_reactome_pathway"] = any_value_in(
        tmp, "ref", member, lambda r: (r.db_object_id, r.val))

    # 5. GO-CAM: aggregate to one row per (gene, term) BEFORE joining
    pairs = (gocam.groupby(["uniprot", "go_id"])
             .agg(gocam_models=("model_id", lambda s: "|".join(sorted(set(s)))),
                  gocam_reactome_import=("reactome_import", "any"))
             .reset_index().rename(columns={"uniprot": "db_object_id"}))
    ann = checked_merge(ann, pairs, ["db_object_id", "go_id"])
    ann["in_gocam"] = ann["gocam_models"].notna()
    ann["gocam_models"] = ann["gocam_models"].fillna("")
    ann["gocam_reactome_import"] = ann["gocam_reactome_import"].fillna(False).astype(bool)
    ann["gocam_same_reference"] = any_value_in(
        ann, "references", set(zip(gocam["uniprot"], gocam["go_id"], gocam["reference"])), triple)

    # 6. gene table: one row per gene product, counts aggregated per key
    membership = pd.concat([reactome, panther_pw], ignore_index=True)[
        ["resource", "uniprot", "pathway_id", "pathway_name", "direct"]]
    base = (ann[ann["source_file"] == "goa_human"].groupby("db_object_id")
            .agg(db=("db", "first"), symbol=("symbol", "first"),
                 db_object_type=("db_object_type", "first")))
    # counts use GOA only: 98 % of the Reactome-GAF BP lines are already in it
    pos = ann[~ann["negated"] & goa]
    genes = base.join([
        pos.groupby("db_object_id").size().rename("n_bp_annotations"),
        pos.groupby("db_object_id")["go_id"].nunique().rename("n_bp_terms"),
        reactome[reactome["direct"]].groupby("uniprot")["pathway_id"].nunique()
            .rename("n_reactome_pathways_direct"),
        reactome.groupby("uniprot")["pathway_id"].nunique().rename("n_reactome_pathways_all"),
        panther_pw.groupby("uniprot")["pathway_id"].nunique().rename("n_panther_pathways"),
        gocam.groupby("uniprot")["model_id"].nunique().rename("n_gocam_models"),
        panther_fam.set_index("uniprot")[["panther_family", "panther_subfamily", "family_name"]],
    ], how="outer")
    genes.index.name = "db_object_id"
    genes = genes.reset_index()
    counts = [c for c in genes.columns if c.startswith("n_")]
    genes[counts] = genes[counts].fillna(0).astype(int)
    genes = genes.fillna("")
    assert genes["db_object_id"].is_unique

    # 7. gene context on each annotation: genes is unique on db_object_id -> many-to-one
    ann = checked_merge(ann, genes[["db_object_id", "panther_family", "n_reactome_pathways_all",
                                    "n_panther_pathways"]], "db_object_id")
    ann["in_reactome"] = ann["n_reactome_pathways_all"] > 0
    ann["in_panther_pathway"] = ann["n_panther_pathways"] > 0

    # 8. write (gzip without timestamp: same input -> same bytes)
    gz = {"method": "gzip", "mtime": 0}
    for name, df in [("annotations_bp", ann), ("genes", genes),
                     ("pathway_membership", membership)]:
        path = OUT / f"{name}.tsv.gz"
        df.to_csv(path, sep="\t", index=False, compression=gz)
        print(f"wrote {path.relative_to(ROOT)}: {len(df):,} rows x {df.shape[1]} columns")


if __name__ == "__main__":
    main()
