"""Build the tidy 2D tables that merge GO annotations and pathway resources.

Design rule: one table per kind of observation (annotation, gene product,
pathway membership, GO term, GO-CAM assertion), one row per observation,
joined by stable identifiers (UniProtKB accession, GO id, pathway id). The
spreadsheet is a view of these tables, never a separate source of truth.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .ontology import GoOntology
from .readers import GafReader, GoCamReader, PantherReader, PathBankReader, ReactomeReader

ROOT = Path(__file__).resolve().parents[2]


def load_yaml(path: str | Path) -> dict:
    return yaml.safe_load(Path(path).read_text(encoding="utf-8"))


def normalise_ref(ref: str) -> str:
    """Reference ids differ in case between files (REACTOME: vs Reactome:)."""
    ref = ref.strip()
    if ref.upper().startswith("REACTOME:"):
        return "Reactome:" + ref.split(":", 1)[1]
    return ref


def eco_to_go_code(path: Path) -> dict[str, str]:
    """ECO id -> GO evidence code, using the 'Default' rows of gaf-eco-mapping."""
    out: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        code, kind, eco = line.split("\t")[:3]
        if kind == "Default":
            out.setdefault(eco.strip(), code.strip())
    return out


@dataclass
class Sources:
    """Paths of every input, read from config/data_sources.yaml."""

    cfg: dict

    def path(self, key: str) -> Path:
        return ROOT / self.cfg["sources"][key]["local"]

    def files(self, key: str) -> list[Path]:
        return [ROOT / f for f in self.cfg["sources"][key].get("files", [])]


class ProvenanceTables:
    """Reads every source once and derives the 2D tables."""

    def __init__(self, pipeline_cfg: str | Path = ROOT / "config" / "pipeline.yaml") -> None:
        self.cfg = load_yaml(pipeline_cfg)
        self.src = Sources(load_yaml(ROOT / self.cfg["sources_config"]))
        self.out = ROOT / self.cfg["output_dir"]
        self.out.mkdir(parents=True, exist_ok=True)
        self.taxon = self.cfg["taxon"]
        self.evidence_group = {code: grp for grp, codes in self.cfg["evidence_groups"].items()
                               for code in codes}
        self.tables: dict[str, pd.DataFrame] = {}
        self.log: list[str] = []

    def note(self, msg: str) -> None:
        print(msg, flush=True)
        self.log.append(msg)

    # ------------------------------------------------------------------ inputs
    def load(self) -> None:
        self.go = GoOntology.from_obo(self.src.path("go_basic"))
        self.note(f"GO: {len(self.go.terms):,} terms, data-version {self.go.data_version}")

        goa = GafReader(self.src.path("goa_human"), "goa_human", self.taxon)
        rgaf = GafReader(self.src.path("reactome_gaf"), "reactome_gaf", self.taxon)
        self.goa_raw, self.rgaf_raw = goa.read(), rgaf.read()
        self.gaf_headers = {"goa_human": goa.header, "reactome_gaf": rgaf.header}
        self.note(f"GOA human: {len(self.goa_raw):,} lines with {self.taxon}")
        self.note(f"Reactome GAF: {len(self.rgaf_raw):,} lines with {self.taxon}")

        self.reactome = ReactomeReader(
            self.src.path("reactome_pathways"), self.src.path("reactome_relation"),
            self.src.path("reactome_uniprot_lowest"), self.src.path("reactome_uniprot_all_levels"),
            self.src.path("reactome_pathways2go")).read()
        self.panther = PantherReader(self.src.path("panther_human")).read()
        gocam = GoCamReader(self.src.path("gocam_json") / "json").read()
        human = gocam["models"]["taxon"] == "NCBITaxon:" + self.taxon.split(":")[1]
        self.gocam_models = gocam["models"][human].reset_index(drop=True)
        a = gocam["assertions"]
        a = a[a["model_id"].isin(self.gocam_models["model_id"])].copy()
        a["reference"] = a["reference"].map(normalise_ref)
        eco = eco_to_go_code(self.src.path("eco_gaf_mapping"))
        a["evidence_code"] = a["eco"].map(eco).fillna("")
        a["uniprot"] = np.where(a["gene"].str.startswith("UniProtKB:"),
                                a["gene"].str.split(":").str[1].str.split("-").str[0], "")
        a["reactome_import"] = a["model_id"].str.startswith("gomodel:R-HSA-")
        self.gocam_assertions = a.reset_index(drop=True)
        self.note(f"GO-CAM: {len(self.gocam_models):,} human models, "
                  f"{len(self.gocam_assertions):,} assertions")

        pb_files = self.src.files("pathbank")
        if all(p.exists() for p in pb_files):
            self.pathbank = PathBankReader(*pb_files).read()
            self.note(f"PathBank: {self.pathbank['members']['pathway_id'].nunique():,} human "
                      f"pathways with proteins")
        else:
            self.pathbank = None
            self.note("PathBank: files missing, PathBank columns left empty")

    # ---------------------------------------------------------------- GO terms
    def build_go_terms(self) -> pd.DataFrame:
        go = self.go
        level1 = {a: set(go.level1_terms(a)) for a in ("P", "F", "C")}
        branches = self.cfg["bp_branches"]
        rows = []
        for t in go.terms.values():
            anc = go.ancestors(t.id, include_self=True) if not t.is_obsolete else frozenset()
            row = {
                "go_id": t.id, "go_name": t.name, "aspect": t.aspect,
                "is_obsolete": t.is_obsolete, "replaced_by": "|".join(t.replaced_by),
                "depth": go.depth(t.id) if not t.is_obsolete else np.nan,
                "n_is_a": len(t.is_a), "n_part_of": len(t.part_of),
                "n_ancestors": len(anc) - 1 if anc else 0,
                "level1_ids": "|".join(sorted(anc & level1.get(t.aspect, set()))),
            }
            row["level1_names"] = "|".join(go.name(i) for i in row["level1_ids"].split("|") if i)
            for gid, label in branches.items():
                row["branch_" + label.replace(" ", "_")] = gid in anc
            rows.append(row)
        df = pd.DataFrame(rows)
        self.tables["go_terms"] = df
        return df

    # ------------------------------------------------------------- annotations
    def _derive(self, gaf: pd.DataFrame) -> pd.DataFrame:
        d = pd.DataFrame({
            "annotation_id": gaf["source_file"] + ":" + gaf["line_no"].astype(str),
            "source_file": gaf["source_file"],
            "db": gaf["db"],
            "db_object_id": gaf["db_object_id"],
            "symbol": gaf["symbol"],
            "db_object_type": gaf["db_object_type"],
            "negated": gaf["qualifier"].str.startswith("NOT"),
            "relation": gaf["qualifier"].str.replace(r"^NOT\|", "", regex=True),
            "go_id_raw": gaf["go_id"],
            "go_id": gaf["go_id"].map(self.go.resolve),
            "aspect": gaf["aspect"],
            "evidence_code": gaf["evidence_code"],
            "references": gaf["references"].str.split("|").map(
                lambda refs: "|".join(normalise_ref(r) for r in refs)),
            "with_from": gaf["with_from"],
            "assigned_by": gaf["assigned_by"],
            "date": gaf["date"],
            "annotation_extension": gaf["annotation_extension"],
            "gene_product_form_id": gaf["gene_product_form_id"],
        })
        d["evidence_group"] = d["evidence_code"].map(self.evidence_group).fillna("unknown")
        refs = d["references"]
        d["n_references"] = refs.str.count(r"\|") + 1
        d["ref_pmid"] = refs.str.findall(r"PMID:\d+").str.join("|")
        d["ref_go_ref"] = refs.str.findall(r"GO_REF:\d+").str.join("|")
        d["ref_reactome"] = refs.str.findall(r"Reactome:R-HSA-\d+").str.join("|")
        d["has_pmid"] = d["ref_pmid"] != ""
        d["with_from_panther_ptn"] = d["with_from"].str.findall(r"PANTHER:PTN\d+").str.join("|")
        d["is_isoform"] = (d["gene_product_form_id"] != "") & (
            d["gene_product_form_id"] != d["db"] + ":" + d["db_object_id"])
        d["has_extension"] = d["annotation_extension"] != ""
        d["year"] = pd.to_numeric(d["date"].str[:4], errors="coerce").astype("Int64")
        return d

    def build_annotations(self) -> pd.DataFrame:
        goa = self._derive(self.goa_raw)
        rg = self._derive(self.rgaf_raw)
        del self.goa_raw, self.rgaf_raw

        # Overlap between the two GAFs, on (gene, GO term, reference) and on (gene, GO term)
        def keys3(d):
            ex = d[["db_object_id", "go_id", "references"]].assign(
                ref=d["references"].str.split("|")).explode("ref")
            return set(zip(ex["db_object_id"], ex["go_id"], ex["ref"]))

        def any_ref_in(d: pd.DataFrame, keys: set) -> pd.Series:
            """True when at least one (gene, GO term, reference) of the row is in keys."""
            ex = d[["db_object_id", "go_id"]].assign(ref=d["references"].str.split("|")).explode("ref")
            hit = pd.Series([(a, b, c) in keys for a, b, c in
                             zip(ex["db_object_id"], ex["go_id"], ex["ref"])], index=ex.index)
            return hit.groupby(level=0).any()

        # a Reactome-GAF line is "also in GOA" when GOA holds it with assigned_by=Reactome
        rg["also_in_goa"] = any_ref_in(rg, keys3(goa[goa["assigned_by"] == "Reactome"]))
        goa["also_in_reactome_gaf"] = any_ref_in(goa, keys3(rg))
        rg["also_in_reactome_gaf"] = True
        goa["also_in_goa"] = True
        ann = pd.concat([goa, rg], ignore_index=True)
        del goa, rg

        # GO term attributes (name, depth, level-1 branches, branch flags)
        terms = self.tables.get("go_terms")
        if terms is None:
            terms = self.build_go_terms()
        term_cols = ["go_id", "go_name", "is_obsolete", "depth", "level1_names"] + \
                    [c for c in terms.columns if c.startswith("branch_")]
        ann = ann.merge(terms[term_cols], on="go_id", how="left")
        ann["go_id_in_ontology"] = ann["go_name"].notna()
        ann["go_id_was_alt"] = ann["go_id"] != ann["go_id_raw"]

        # GO-CAM: same gene and same GO term in a human production model
        g = self.gocam_assertions[self.gocam_assertions["uniprot"] != ""]
        by_pair = (g.groupby(["uniprot", "go_id"])
                   .agg(gocam_models=("model_id", lambda s: "|".join(sorted(set(s)))),
                        gocam_reactome_import=("reactome_import", "any"))
                   .reset_index().rename(columns={"uniprot": "db_object_id"}))
        ann = ann.merge(by_pair, on=["db_object_id", "go_id"], how="left")
        ann["in_gocam"] = ann["gocam_models"].notna()
        ann["gocam_models"] = ann["gocam_models"].fillna("")
        ann["gocam_reactome_import"] = ann["gocam_reactome_import"].fillna(False).astype(bool)
        ann["gocam_same_reference"] = any_ref_in(
            ann, set(zip(g["uniprot"], g["go_id"], g["reference"])))

        # Reactome references: pathway or reaction? gene member of that pathway?
        rpw = set(self.reactome["pathways"]["pathway_id"])
        all_lv = self.reactome["members"]
        all_lv = all_lv[all_lv["level"] == "all_levels"]
        member = set(zip(all_lv["uniprot"], all_lv["pathway_id"]))
        rx = ann.loc[ann["ref_reactome"] != "", ["db_object_id", "ref_reactome"]]
        rx = rx.assign(rid=rx["ref_reactome"].str.split("|")).explode("rid")
        rx["rid"] = rx["rid"].str.replace("Reactome:", "", regex=False)
        rx["is_pw"] = rx["rid"].isin(rpw)
        rx["member"] = [(u, r) in member for u, r in zip(rx["db_object_id"], rx["rid"])]
        agg = rx.groupby(level=0)[["is_pw", "member"]].any()
        ann["ref_reactome_is_pathway"] = agg["is_pw"].reindex(ann.index).fillna(False).astype(bool)
        ann["gene_in_referenced_reactome_pathway"] = (
            agg["member"].reindex(ann.index).fillna(False).astype(bool))

        # Gene-level pathway context (resource membership, PANTHER family)
        gp = self.build_gene_products(ann) if "gene_products" not in self.tables \
            else self.tables["gene_products"]
        ann = ann.merge(gp[["db_object_id", "panther_family", "in_reactome", "in_panther_pathway",
                            "in_pathbank"]], on="db_object_id", how="left")
        for c in ["in_reactome", "in_panther_pathway", "in_pathbank"]:
            ann[c] = ann[c].fillna(False).astype(bool)
        ann["panther_family"] = ann["panther_family"].fillna("")

        for c in ["source_file", "db", "db_object_type", "relation", "aspect", "evidence_code",
                  "evidence_group", "assigned_by"]:
            ann[c] = ann[c].astype("category")
        self.tables["annotations"] = ann
        self.note(f"annotations table: {len(ann):,} rows x {ann.shape[1]} columns")
        return ann

    # ----------------------------------------------------------- gene products
    def build_gene_products(self, ann: pd.DataFrame) -> pd.DataFrame:
        """One row per gene product (UniProtKB, RNAcentral or ComplexPortal id)."""
        base = (ann[ann["source_file"] == "goa_human"]
                .groupby("db_object_id", observed=True)
                .agg(db=("db", "first"), symbol=("symbol", "first"),
                     db_object_type=("db_object_type", "first")))
        counts = pd.crosstab(ann["db_object_id"], ann["aspect"]).add_prefix("n_annot_")
        bp = ann[(ann["aspect"] == "P") & ~ann["negated"]]
        bp_groups = pd.crosstab(bp["db_object_id"], bp["evidence_group"]).add_prefix("n_bp_")
        bp_terms = bp.groupby("db_object_id")["go_id"].nunique().rename("n_bp_terms")
        bp_react = (bp[bp["assigned_by"] == "Reactome"].groupby("db_object_id")["go_id"]
                    .nunique().rename("n_bp_terms_reactome_assigned"))
        gp = base.join([counts, bp_groups, bp_terms, bp_react], how="outer")

        r = self.reactome["members"]
        for level in ["lowest", "all_levels"]:
            s = r[r["level"] == level].groupby("uniprot")["pathway_id"].nunique()
            gp = gp.join(s.rename(f"n_reactome_pathways_{level}"), how="outer")
        pp = self.panther["proteins"].drop_duplicates("uniprot").set_index("uniprot")
        gp = gp.join(pp[["panther_family", "panther_subfamily", "family_name", "protein_class"]],
                     how="outer")
        gp = gp.join(self.panther["pathways"].groupby("uniprot")["panther_pathway_id"]
                     .nunique().rename("n_panther_pathways"), how="outer")
        if self.pathbank is not None:
            gp = gp.join(self.pathbank["members"].groupby("uniprot")["pathway_id"].nunique()
                         .rename("n_pathbank_pathways"), how="outer")
        else:
            gp["n_pathbank_pathways"] = np.nan
        gc = self.gocam_assertions[self.gocam_assertions["uniprot"] != ""]
        gp = gp.join(gc.groupby("uniprot")["model_id"].nunique().rename("n_gocam_models"),
                     how="outer")

        gp.index.name = "db_object_id"
        gp = gp.reset_index()
        num = [c for c in gp.columns if c.startswith("n_")]
        if self.pathbank is None:
            num.remove("n_pathbank_pathways")
        gp[num] = gp[num].fillna(0).astype(int)
        for c in ["db", "symbol", "db_object_type", "panther_family", "panther_subfamily",
                  "family_name", "protein_class"]:
            gp[c] = gp[c].fillna("")
        gp["in_goa"] = gp["db"] != ""
        gp["in_reactome"] = gp["n_reactome_pathways_lowest"] > 0
        gp["in_panther_family"] = gp["panther_family"] != ""
        gp["in_panther_pathway"] = gp["n_panther_pathways"] > 0
        gp["in_pathbank"] = gp["n_pathbank_pathways"].fillna(0) > 0
        gp["in_gocam"] = gp["n_gocam_models"] > 0
        self.tables["gene_products"] = gp
        self.note(f"gene_products table: {len(gp):,} rows")
        return gp

    # ---------------------------------------------------------------- pathways
    def build_pathways(self) -> tuple[pd.DataFrame, pd.DataFrame]:
        r = self.reactome
        rel = r["relations"]
        parents = rel.groupby("child_id")["parent_id"].agg(lambda s: "|".join(sorted(s)))
        all_children = set(rel["child_id"])
        tops = sorted(set(r["pathways"]["pathway_id"]) - all_children)
        parent_map = rel.groupby("child_id")["parent_id"].apply(list).to_dict()

        def top_levels(pid: str) -> str:
            seen, stack, out = set(), [pid], set()
            while stack:
                x = stack.pop()
                if x in seen:
                    continue
                seen.add(x)
                ps = parent_map.get(x, [])
                if not ps:
                    out.add(x)
                stack.extend(ps)
            return "|".join(sorted(out))

        name = dict(zip(r["pathways"]["pathway_id"], r["pathways"]["pathway_name"]))
        go_x = r.get("pathways2go")
        go_map = (go_x.groupby("pathway_id")["go_id"].agg(lambda s: "|".join(sorted(set(s))))
                  if go_x is not None else pd.Series(dtype=str))
        low = r["members"][r["members"]["level"] == "lowest"]
        allv = r["members"][r["members"]["level"] == "all_levels"]
        rp = r["pathways"][["pathway_id", "pathway_name"]].copy()
        rp["resource"] = "Reactome"
        rp["parent_ids"] = rp["pathway_id"].map(parents).fillna("")
        rp["top_level_ids"] = rp["pathway_id"].map(top_levels)
        rp["top_level_names"] = rp["top_level_ids"].map(
            lambda s: "|".join(name.get(i, i) for i in s.split("|")))
        rp["is_top_level"] = rp["pathway_id"].isin(tops)
        rp["n_proteins_direct"] = rp["pathway_id"].map(low.groupby("pathway_id")["uniprot"].nunique()).fillna(0).astype(int)
        rp["n_proteins_all_levels"] = rp["pathway_id"].map(allv.groupby("pathway_id")["uniprot"].nunique()).fillna(0).astype(int)
        rp["go_xrefs"] = rp["pathway_id"].map(go_map).fillna("")

        pth = self.panther["pathways"]
        pp = (pth.groupby(["panther_pathway_id", "pathway_name"])["uniprot"].nunique()
              .reset_index(name="n_proteins_direct")
              .rename(columns={"panther_pathway_id": "pathway_id"}))
        pp["resource"] = "PANTHER"
        pp["n_proteins_all_levels"] = pp["n_proteins_direct"]
        frames = [rp, pp]
        if self.pathbank is not None:
            pbm = self.pathbank["members"]
            pb = (pbm.groupby(["pathway_id", "pathway_name", "subject"])["uniprot"].nunique()
                  .reset_index(name="n_proteins_direct"))
            pb["resource"] = "PathBank"
            pb["n_proteins_all_levels"] = pb["n_proteins_direct"]
            frames.append(pb)
        pathways = pd.concat(frames, ignore_index=True)
        cols = ["resource", "pathway_id", "pathway_name"]
        pathways = pathways[cols + [c for c in pathways.columns if c not in cols]]

        m_r = low.assign(resource="Reactome")[["resource", "uniprot", "pathway_id", "evidence"]]
        m_p = pth.assign(resource="PANTHER", evidence="")[
            ["resource", "uniprot", "panther_pathway_id", "evidence"]].rename(
            columns={"panther_pathway_id": "pathway_id"}).drop_duplicates()
        members = [m_r, m_p]
        if self.pathbank is not None:
            members.append(self.pathbank["members"].assign(resource="PathBank", evidence="")[
                ["resource", "uniprot", "pathway_id", "evidence"]].drop_duplicates())
        # key: (resource, canonical uniprot, pathway, evidence); isoform rows collapse here
        membership = pd.concat(members, ignore_index=True).drop_duplicates(ignore_index=True)
        membership["resource"] = membership["resource"].astype("category")
        self.tables["pathways"] = pathways
        self.tables["pathway_membership"] = membership
        self.note(f"pathways: {len(pathways):,}; memberships (direct level): {len(membership):,}")
        return pathways, membership

    # ----------------------------------------------------------------- GO-CAM
    def build_gocam(self) -> None:
        self.tables["gocam_models"] = self.gocam_models
        self.tables["gocam_assertions"] = self.gocam_assertions
        self.tables["panther_goslim"] = self.panther["goslim"]

    # ------------------------------------------------------------------ output
    def write_tsv(self) -> list[Path]:
        written = []
        for name, df in self.tables.items():
            p = self.out / f"{name}.tsv.gz"
            df.to_csv(p, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
            written.append(p)
            self.note(f"wrote {p.relative_to(ROOT)} ({len(df):,} rows)")
        (self.out / "build_log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        return written

    def run(self) -> None:
        self.load()
        self.build_go_terms()
        self.build_pathways()
        self.build_annotations()
        self.build_gocam()
        self.write_tsv()
