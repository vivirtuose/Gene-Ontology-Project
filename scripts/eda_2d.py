"""Exploratory analysis of the merged 2D tables (descriptive only).

    python -I scripts/eda_2d.py [--config config/pipeline.yaml]

Reads data/processed/*.tsv.gz (scripts/build_tables.py) and writes to
results/eda/: figures/*.png, tables/*.tsv (one table behind every figure)
and EDA_summary.md.

Status: exploratory / pilot. Nothing here is a confirmatory analysis; the
circularity indicators below are raw flags, NOT the C0-C3 classification,
whose rules must be frozen in the preregistration.

Default population: Biological Process (aspect P) lines of the UniProt-GOA
human GAF, NOT-qualified lines excluded. The Reactome GAF is reported apart
because 98 % of its BP lines are already in GOA (see table 01).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from godata.tables import load_yaml  # noqa: E402

# Validated categorical palette (dataviz reference instance, light mode):
# fixed order, never cycled. Three slots are below 3:1 contrast on the surface,
# so every figure ships with its table (tables/*.tsv) and direct labels.
PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
SURFACE, INK, MUTED, GRID = "#fcfcfb", "#1f1f1e", "#6b6b68", "#e6e6e3"
SEQ_BLUE = "#2a78d6"
EVIDENCE_ORDER = ["experimental", "high_throughput", "phylogenetic", "computational",
                  "author_statement", "curator_statement", "electronic"]
GROUP_COLOR = dict(zip(EVIDENCE_ORDER, PALETTE))

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "font.size": 9, "axes.titlesize": 11, "axes.titleweight": "bold",
    "legend.frameon": False, "figure.dpi": 150,
})


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    """Wilson score 95 % interval for a binomial proportion."""
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (centre - half, centre + half)


class Eda:
    def __init__(self, cfg_path: Path) -> None:
        self.cfg = load_yaml(cfg_path)
        self.inp = ROOT / self.cfg["output_dir"]
        self.out = ROOT / self.cfg["figures_dir"]
        (self.out / "figures").mkdir(parents=True, exist_ok=True)
        (self.out / "tables").mkdir(parents=True, exist_ok=True)
        self.md: list[str] = []

    # --------------------------------------------------------------- helpers
    def read(self, name: str, **kw) -> pd.DataFrame:
        return pd.read_csv(self.inp / f"{name}.tsv.gz", sep="\t", low_memory=False, **kw)

    def table(self, df: pd.DataFrame, name: str) -> pd.DataFrame:
        df.to_csv(self.out / "tables" / f"{name}.tsv", sep="\t", index=False)
        return df

    def save(self, fig, name: str) -> None:
        fig.savefig(self.out / "figures" / f"{name}.png", bbox_inches="tight")
        plt.close(fig)
        self.md.append(f"![{name}](figures/{name}.png)\n")

    def section(self, title: str, text: str = "") -> None:
        self.md.append(f"\n## {title}\n")
        if text:
            self.md.append(text + "\n")

    def md_table(self, df: pd.DataFrame, max_rows: int = 30) -> None:
        d = df.head(max_rows)
        self.md.append("| " + " | ".join(map(str, d.columns)) + " |")
        self.md.append("|" + "---|" * len(d.columns))
        for row in d.itertuples(index=False):
            cells = [f"{v:,.4g}" if isinstance(v, float) else
                     (f"{v:,}" if isinstance(v, (int, np.integer)) else str(v)) for v in row]
            self.md.append("| " + " | ".join(cells) + " |")
        self.md.append("")

    # ------------------------------------------------------------------ load
    def load(self) -> None:
        cols = ["source_file", "db", "db_object_id", "db_object_type", "negated", "aspect",
                "go_id", "evidence_code", "evidence_group", "assigned_by", "has_pmid",
                "n_references", "with_from_panther_ptn", "year", "depth", "level1_names",
                "also_in_goa", "also_in_reactome_gaf", "in_gocam", "gocam_reactome_import",
                "gene_in_referenced_reactome_pathway", "in_reactome", "in_panther_pathway",
                "panther_family", "is_isoform", "has_extension"]
        self.ann = self.read("annotations", usecols=cols)
        self.gp = self.read("gene_products", keep_default_na=False, na_values=[""])
        self.pw = self.read("pathways", keep_default_na=False, na_values=[""])
        goa = self.ann[self.ann["source_file"] == "goa_human"]
        self.bp = goa[(goa["aspect"] == "P") & ~goa["negated"]].copy()
        self.bp["with_from_panther_ptn"] = self.bp["with_from_panther_ptn"].fillna("")

    # -------------------------------------------------------------- analyses
    def dimensions(self) -> None:
        a = self.ann
        rows = []
        for (src, asp), d in a.groupby(["source_file", "aspect"]):
            rows.append({"source_file": src, "aspect": asp, "n_lines": len(d),
                         "n_negated": int(d["negated"].sum()),
                         "n_gene_products": d["db_object_id"].nunique(),
                         "n_go_terms": d["go_id"].nunique(),
                         "n_assigned_by": d["assigned_by"].nunique(),
                         "n_evidence_codes": d["evidence_code"].nunique()})
        dims = self.table(pd.DataFrame(rows), "01_dimensions_by_source_and_aspect")
        rg = a[(a["source_file"] == "reactome_gaf") & (a["aspect"] == "P")]
        k, n = int(rg["also_in_goa"].sum()), len(rg)
        lo, hi = wilson(k, n)
        self.section("1. Dimensions",
                     "Lignes de GAF (taxon:9606) par fichier et par aspect. "
                     f"Lignes BP du GAF Reactome déjà présentes dans GOA (même gène, terme, "
                     f"référence ; assigned_by=Reactome) : {k:,}/{n:,} = {k/n:.1%} "
                     f"(IC95 Wilson {lo:.1%}–{hi:.1%}).")
        self.md_table(dims)
        gp = self.gp
        types = (gp[gp["in_goa"]].groupby("db_object_type").size()
                 .rename("n_gene_products").reset_index()
                 .sort_values("n_gene_products", ascending=False))
        self.table(types, "01b_gene_products_by_type")
        self.md.append("Produits de gènes présents dans GOA, par type :\n")
        self.md_table(types)

    def per_protein(self) -> None:
        bp = self.bp[self.bp["db"] == "UniProtKB"]
        per = bp.groupby("db_object_id").agg(n_annotations=("go_id", "size"),
                                             n_terms=("go_id", "nunique"))
        q = per.describe(percentiles=[.1, .25, .5, .75, .9, .99]).T.reset_index()
        q = q.rename(columns={"index": "measure"})
        self.table(q, "02_bp_annotations_per_protein_quantiles")
        counts = per["n_annotations"].value_counts().sort_index().rename_axis(
            "n_annotations").reset_index(name="n_proteins")
        self.table(counts, "02b_bp_annotations_per_protein_histogram")
        prot_goa = int((self.gp["db"] == "UniProtKB").sum())
        no_bp = prot_goa - len(per)
        self.section("2. Nombre d'associations BP par protéine",
                     f"{len(per):,} protéines UniProtKB ont au moins une annotation BP positive ; "
                     f"{no_bp:,} protéines de GOA n'en ont aucune (MF/CC seulement). "
                     f"Médiane {per['n_annotations'].median():.0f} annotations "
                     f"({per['n_terms'].median():.0f} termes distincts), maximum "
                     f"{per['n_annotations'].max():,}.")
        self.md_table(q)

        fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
        for ax, col, label in [(axes[0], "n_annotations", "annotations BP (lignes)"),
                               (axes[1], "n_terms", "termes BP distincts")]:
            v = per[col]
            # integer-edged log bins have unequal widths: plot counts per unit of
            # the variable so that wide bins are not inflated
            bins = np.unique(np.round(np.logspace(0, np.log10(v.max() + 1), 30)))
            counts, edges = np.histogram(v, bins=bins)
            width = np.diff(edges)
            ax.bar(edges[:-1], counts / width, width=width, align="edge", color=SEQ_BLUE,
                   edgecolor=SURFACE, linewidth=1)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.axvline(v.median(), color=INK, linewidth=1, linestyle="--")
            ax.text(v.median() * 1.1, ax.get_ylim()[1] * 0.92, f"médiane = {v.median():.0f}",
                    color=INK, fontsize=8)
            ax.set_xlabel(f"Nombre d'{label} par protéine (échelle log)")
            ax.set_ylabel("Protéines par valeur (moyenne de la classe, log)")
        fig.suptitle("Distribution des associations GO BP par protéine (GOA humain, hors NOT)",
                     fontweight="bold", x=0.01, ha="left")
        self.save(fig, "02_bp_annotations_per_protein")

        # Lorenz-type concentration: share of annotations carried by top proteins
        s = np.sort(per["n_annotations"].to_numpy())[::-1]
        top10 = s[: max(1, len(s) // 10)].sum() / s.sum()
        self.md.append(f"Concentration : les 10 % de protéines les plus annotées portent "
                       f"{top10:.1%} des annotations BP.\n")

    def evidence(self) -> None:
        bp = self.bp
        ev = (bp.groupby(["evidence_group", "evidence_code"]).size().rename("n").reset_index()
              .sort_values("n", ascending=False))
        ev["share"] = ev["n"] / ev["n"].sum()
        ci = [wilson(k, len(bp)) for k in ev["n"]]
        ev["ci95_low"], ev["ci95_high"] = [c[0] for c in ci], [c[1] for c in ci]
        self.table(ev, "03_bp_evidence_codes")
        grp = (bp.groupby("evidence_group").agg(n_annotations=("go_id", "size"),
                                                n_gene_products=("db_object_id", "nunique"),
                                                pct_with_pmid=("has_pmid", "mean"))
               .reindex(EVIDENCE_ORDER).dropna(how="all").reset_index())
        grp["share"] = grp["n_annotations"] / grp["n_annotations"].sum()
        self.table(grp, "03b_bp_evidence_groups")
        self.section("3. Le GOA BP décrit par type de preuve",
                     "Codes de preuve GO regroupés selon la documentation GO "
                     "(config/pipeline.yaml). IC95 de Wilson sur chaque proportion. "
                     "n_gene_products compte tous les produits (protéines, ARN, complexes).")
        self.md_table(grp)

        fig, ax = plt.subplots(figsize=(8, 5))
        ev_plot = ev.sort_values("n")
        y = np.arange(len(ev_plot))
        ax.barh(y, ev_plot["n"], color=[GROUP_COLOR.get(g, MUTED) for g in ev_plot["evidence_group"]],
                height=0.7, edgecolor=SURFACE, linewidth=2)
        ax.set_yticks(y, ev_plot["evidence_code"])
        for yi, (n, sh) in enumerate(zip(ev_plot["n"], ev_plot["share"])):
            ax.text(n, yi, f"  {n:,} ({sh:.1%})", va="center", fontsize=7.5, color=INK)
        ax.set_xlabel("Nombre d'annotations BP")
        ax.grid(axis="y", visible=False)
        handles = [plt.Rectangle((0, 0), 1, 1, color=GROUP_COLOR[g]) for g in EVIDENCE_ORDER
                   if g in set(ev["evidence_group"])]
        ax.legend(handles, [g for g in EVIDENCE_ORDER if g in set(ev["evidence_group"])],
                  title="Groupe de preuve", loc="lower right")
        ax.set_xlim(0, ev["n"].max() * 1.25)
        ax.set_title("Annotations GO BP humaines par code de preuve", loc="left")
        self.save(fig, "03_bp_evidence_codes")

    def origin(self) -> None:
        bp = self.bp
        top = bp["assigned_by"].value_counts()
        keep = top.index[:12]
        ct = pd.crosstab(bp["assigned_by"].where(bp["assigned_by"].isin(keep), "Autres"),
                         bp["evidence_group"])
        ct = ct.reindex(columns=[g for g in EVIDENCE_ORDER if g in ct.columns], fill_value=0)
        ct["total"] = ct.sum(axis=1)
        ct = ct.sort_values("total", ascending=False)
        out = ct.reset_index().rename(columns={"index": "assigned_by"})
        out["share_of_bp"] = out["total"] / out["total"].sum()
        self.table(out, "04_bp_assigned_by_x_evidence_group")
        self.section("4. Proportion d'origine (assigned_by)",
                     "Ressource productrice de chaque annotation BP, croisée avec le groupe "
                     "de preuve. Les 12 premières ressources sont montrées, le reste est "
                     "regroupé dans « Autres ».")
        self.md_table(out[["assigned_by", "total", "share_of_bp"]])

        shares = ct.drop(columns="total").div(ct["total"], axis=0)
        fig, ax = plt.subplots(figsize=(9, 5))
        y = np.arange(len(shares))[::-1]
        left = np.zeros(len(shares))
        for g in shares.columns:
            ax.barh(y, shares[g], left=left, color=GROUP_COLOR[g], height=0.72,
                    edgecolor=SURFACE, linewidth=2, label=g)
            left += shares[g].to_numpy()
        ax.set_yticks(y, [f"{i}  (n={t:,})" for i, t in zip(shares.index, ct["total"])])
        ax.set_xlim(0, 1)
        ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
        ax.grid(axis="y", visible=False)
        ax.legend(ncol=4, loc="upper left", bbox_to_anchor=(0, -0.08), title="Groupe de preuve")
        ax.set_title("Origine des annotations BP : ressource × groupe de preuve", loc="left")
        self.save(fig, "04_bp_assigned_by_x_evidence_group")

    def references(self) -> None:
        bp = self.bp
        r = (bp.groupby("evidence_group").agg(n=("go_id", "size"),
                                              mean_n_references=("n_references", "mean"),
                                              share_with_pmid=("has_pmid", "mean"))
             .reindex(EVIDENCE_ORDER).dropna(how="all").reset_index())
        self.table(r, "05_bp_references_by_evidence_group")
        self.section("5. Références bibliographiques",
                     "Part des annotations qui citent au moins un PMID (les autres citent un "
                     "GO_REF de pipeline ou un identifiant Reactome) : c'est le champ utilisé "
                     "pour la catégorie C3.")
        self.md_table(r)

    def depth(self) -> None:
        bp = self.bp.dropna(subset=["depth"])
        d = (bp.groupby(["evidence_group", "depth"]).size().rename("n").reset_index())
        self.table(d, "06_bp_term_depth_by_evidence_group")
        med = bp.groupby("evidence_group")["depth"].median().reindex(EVIDENCE_ORDER).dropna()
        self.section("6. Spécificité des termes annotés",
                     "Profondeur du terme (plus long chemin is_a/part_of jusqu'à la racine BP). "
                     "Médianes par groupe : " + ", ".join(f"{g} {v:.0f}" for g, v in med.items()) + ".")
        fig, ax = plt.subplots(figsize=(8, 4))
        for g in EVIDENCE_ORDER:
            s = d[d["evidence_group"] == g]
            if s.empty or s["n"].sum() < 500:
                continue
            share = s.set_index("depth")["n"] / s["n"].sum()
            ax.plot(share.index, share.values, color=GROUP_COLOR[g], linewidth=2, marker="o",
                    markersize=4, label=g)
        ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
        ax.set_xlabel("Profondeur du terme GO BP annoté")
        ax.set_ylabel("Part des annotations du groupe")
        ax.legend(title="Groupe (≥ 500 annotations)")
        ax.set_title("Profondeur des termes annotés selon le type de preuve", loc="left")
        self.save(fig, "06_bp_term_depth_by_evidence_group")

    def branches(self) -> None:
        bp = self.bp
        lv = bp[["level1_names"]].assign(branch=bp["level1_names"].fillna("").str.split("|")).explode("branch")
        lv = lv[lv["branch"] != ""]
        b = lv["branch"].value_counts().rename_axis("level1_branch").reset_index(name="n_annotations")
        b["share_of_bp_annotations"] = b["n_annotations"] / len(bp)
        self.table(b, "07_bp_level1_branches")
        self.section("7. Branches de premier niveau de BP",
                     "Une annotation compte dans chaque branche de premier niveau qu'elle atteint "
                     "par propagation (les branches se recouvrent, la somme dépasse 100 %). "
                     "C'est la raison d'être de la vue 3D : ce champ est multivalué en 2D.")
        self.md_table(b.head(20))
        fig, ax = plt.subplots(figsize=(8, 6))
        top = b.head(20).iloc[::-1]
        ax.barh(top["level1_branch"], top["share_of_bp_annotations"], color=SEQ_BLUE,
                height=0.7, edgecolor=SURFACE, linewidth=2)
        for yi, v in enumerate(top["share_of_bp_annotations"]):
            ax.text(v, yi, f" {v:.0%}", va="center", fontsize=7.5)
        ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
        ax.grid(axis="y", visible=False)
        ax.set_title("Part des annotations BP sous chaque branche de 1er niveau (top 20)", loc="left")
        self.save(fig, "07_bp_level1_branches")

    def coverage(self) -> None:
        gp = self.gp[(self.gp["db"].fillna("UniProtKB") == "UniProtKB")]
        has_bp = gp["n_bp_terms"].fillna(0) > 0  # positive BP annotation in either GAF
        flags = pd.DataFrame({
            "GO BP": has_bp,
            "Reactome": gp["in_reactome"],
            "PANTHER famille": gp["in_panther_family"],
            "PANTHER pathway": gp["in_panther_pathway"],
            "GO-CAM": gp["in_gocam"],
            "PathBank": gp["in_pathbank"],
        }).astype(bool)
        tot = flags.sum().rename("n_proteins").reset_index().rename(columns={"index": "resource"})
        self.table(tot, "08_protein_coverage_by_resource")
        combo = flags.apply(lambda r: " + ".join(c for c in flags.columns if r[c]) or "(aucune : MF/CC seulement)",
                            axis=1).value_counts().rename_axis("combination").reset_index(name="n_proteins")
        self.table(combo, "08b_protein_resource_combinations")
        pb_note = "" if flags["PathBank"].any() else \
            " PathBank n'est pas encore téléchargé : sa colonne est vide."
        self.section("8. Couverture des protéines par ressource",
                     f"Univers : {len(gp):,} accessions UniProtKB vues dans au moins une source."
                     + pb_note)
        self.md_table(tot)
        self.md.append("Combinaisons les plus fréquentes (lecture type UpSet) :\n")
        self.md_table(combo.head(12))
        fig, ax = plt.subplots(figsize=(9, 4.5))
        top = combo.head(12).iloc[::-1]
        ax.barh(top["combination"], top["n_proteins"], color=SEQ_BLUE, height=0.7,
                edgecolor=SURFACE, linewidth=2)
        for yi, v in enumerate(top["n_proteins"]):
            ax.text(v, yi, f" {v:,}", va="center", fontsize=7.5)
        ax.grid(axis="y", visible=False)
        ax.set_xlabel("Nombre de protéines")
        ax.set_title("Protéines par combinaison de ressources (12 plus fréquentes)", loc="left")
        self.save(fig, "08_protein_resource_combinations")

    def pathways(self) -> None:
        pw = self.pw
        s = (pw.groupby("resource")["n_proteins_all_levels"]
             .describe(percentiles=[.25, .5, .75, .9]).reset_index())
        self.table(s, "09_pathway_sizes_by_resource")
        self.section("9. Taille des pathways",
                     "Nombre de protéines par pathway (Reactome : propagé à tous les niveaux "
                     "de la hiérarchie).")
        self.md_table(s)
        fig, ax = plt.subplots(figsize=(8, 3.8))
        for i, (res, d) in enumerate(pw.groupby("resource")):
            v = d["n_proteins_all_levels"][d["n_proteins_all_levels"] > 0].sort_values()
            ax.plot(v.values, np.arange(1, len(v) + 1) / len(v), color=PALETTE[i], linewidth=2,
                    label=f"{res} ({len(v):,} pathways)", drawstyle="steps-post")
        ax.set_xscale("log")
        ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
        ax.set_xlabel("Protéines par pathway (log)")
        ax.set_ylabel("Part cumulée des pathways")
        ax.legend()
        ax.set_title("Distribution cumulée de la taille des pathways", loc="left")
        self.save(fig, "09_pathway_sizes")

    def circularity_flags(self) -> None:
        bp = self.bp
        n = len(bp)
        flags = {
            "assigned_by = Reactome": bp["assigned_by"] == "Reactome",
            "Reactome : gène membre du pathway cité en référence":
                bp["gene_in_referenced_reactome_pathway"],
            "(gène, terme) présent dans un GO-CAM importé de Reactome": bp["gocam_reactome_import"],
            "(gène, terme) présent dans un GO-CAM (tout modèle)": bp["in_gocam"],
            "IBA avec nœud PANTHER (PTN) en With/From": bp["with_from_panther_ptn"] != "",
            "IBA et gène membre d'un pathway PANTHER":
                (bp["with_from_panther_ptn"] != "") & bp["in_panther_pathway"],
            "Gène membre d'au moins un pathway Reactome": bp["in_reactome"],
        }
        rows = []
        for label, f in flags.items():
            k = int(f.fillna(False).astype(bool).sum())
            lo, hi = wilson(k, n)
            rows.append({"indicator": label, "n_annotations": k, "share": k / n,
                         "ci95_low": lo, "ci95_high": hi})
        t = self.table(pd.DataFrame(rows), "10_raw_circularity_indicators")
        self.section("10. Indicateurs bruts de dépendance (exploratoires)",
                     f"Sur {n:,} annotations BP positives de GOA. Ces drapeaux ne sont PAS la "
                     "classification C0–C3 : ils indiquent quels champs portent l'information "
                     "et dans quel ordre de grandeur. Une annotation peut cumuler plusieurs "
                     "drapeaux. Les règles définitives seront figées au pré-enregistrement.")
        self.md_table(t)

    def dates(self) -> None:
        bp = self.bp.dropna(subset=["year"])
        d = pd.crosstab(bp["year"].astype(int), bp["evidence_group"]).reindex(
            columns=[g for g in EVIDENCE_ORDER if g in bp["evidence_group"].unique()], fill_value=0)
        self.table(d.reset_index(), "11_bp_annotation_date_by_group")
        self.section("11. Date des annotations",
                     "Colonne 14 du GAF : date de la dernière vérification ou modification "
                     "de la ligne, pas sa date de création : elle ne date pas l'origine de la preuve.")
        fig, ax = plt.subplots(figsize=(8, 3.8))
        for g in d.columns:
            if d[g].sum() < 500:
                continue
            ax.plot(d.index, d[g], color=GROUP_COLOR[g], linewidth=2, label=g)
        ax.set_yscale("log")
        ax.set_xlabel("Année (colonne date du GAF)")
        ax.set_ylabel("Annotations BP (log)")
        ax.legend(ncol=2)
        ax.set_title("Date des annotations BP par groupe de preuve", loc="left")
        self.save(fig, "11_bp_annotation_date_by_group")

    def run(self) -> None:
        self.load()
        self.md.append("# Analyse exploratoire du tableau 2D (GO BP humain x pathways)\n")
        self.md.append("Généré par `scripts/eda_2d.py` à partir de `data/processed/`. "
                       "Statut : **exploratoire (phase pilote)**, à déclarer dans la section 1.3 "
                       "du pré-enregistrement. Population par défaut : lignes BP du GAF GOA "
                       "humain, sans les annotations NOT.\n")
        for step in [self.dimensions, self.per_protein, self.evidence, self.origin,
                     self.references, self.depth, self.branches, self.coverage,
                     self.pathways, self.circularity_flags, self.dates]:
            step()
            print(f"done: {step.__name__}", flush=True)
        (self.out / "EDA_summary.md").write_text("\n".join(self.md), encoding="utf-8")
        print(f"wrote {(self.out / 'EDA_summary.md').relative_to(ROOT)}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=ROOT / "config" / "pipeline.yaml", type=Path)
    Eda(ap.parse_args().config).run()


if __name__ == "__main__":
    main()
