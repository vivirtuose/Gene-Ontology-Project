#!/usr/bin/env python3
"""Task 3.4 - Concentration of GO BP pairs on proteins, and PANTHER families.

Question: are Reactome-derived GO annotations concentrated on a few proteins,
like the annotations of the whole GOA, and which PANTHER families do these
proteins belong to?

A pair is a (protein, GO term) couple, counted once whatever the number of
GAF lines. A Reactome pair is a pair with at least one C1 line (rule C1
applied to Reactome: assigned_by = Reactome, otherwise a reference starting
with "Reactome:", case-insensitive).

Outputs:
    tables/13_concentration.tsv   concentration curves (GOA and Reactome)
    tables/13_families.tsv        PANTHER families: share of Reactome vs GOA pairs
    tables/13_summary.tsv         key figures
    figures/13_concentration.png  curve (left) and top 10 families (right)

Usage:
    python 13_concentration_families.py --gaf HUMAN-uniprot.gaf.gz \
        --panther PTHR19.0_human.txt --outdir .
"""
import argparse
import csv
import re
import gzip
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TOP_SHARE = 0.10        # top 10 % most annotated proteins
N_TOP_FAMILIES = 10
NO_FAMILY = "no_family"

COLOR_GOA = "#257de0"
COLOR_REACTOME = "#f47230"
COLOR_TEXT = "#191919"
COLOR_SECONDARY = "#666666"
COLOR_GRID = "#e5e5e5"


# ---------------------------------------------------------------- reading
def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def is_c1_reactome(assigned_by, references):
    if assigned_by.strip().lower() == "reactome":
        return True
    return any(r.strip().lower().startswith("reactome:") for r in references)


def read_gaf(path):
    """Return two dicts {protein: set of GO terms}: all pairs, Reactome pairs.
    Keeps human UniProtKB BP lines without NOT (same scope as task 2.2)."""
    goa, reactome = defaultdict(set), defaultdict(set)
    symbols = {}
    with open_text(path) as f:
        for raw in f:
            if raw.startswith("!") or not raw.strip():
                continue
            c = raw.rstrip("\n").split("\t")
            if (c[8] != "P" or c[0] != "UniProtKB"
                    or "taxon:9606" not in c[12].split("|")
                    or "NOT" in c[3].split("|")):
                continue
            goa[c[1]].add(c[4])
            symbols[c[1]] = c[2]
            refs = [r for r in c[5].split("|") if r.strip()]
            if is_c1_reactome(c[14], refs):
                reactome[c[1]].add(c[4])
    return goa, reactome, symbols


def read_panther(path):
    """Return {uniprot_id: family id without ':SF'} and {family id: family name}."""
    family, names = {}, {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 5 or not c[3]:
                continue
            fid = c[3].split(":")[0]
            family[c[1]] = fid
            names[fid] = c[4]
    return family, names


# ---------------------------------------------------------------- concentration
def concentration_curve(counts, step=1):
    """counts: pairs per protein. Returns [(protein %, cumulative pair %)]."""
    v = sorted(counts, reverse=True)
    n, total = len(v), sum(v)
    cum = [0]
    for x in v:
        cum.append(cum[-1] + x)
    return [(p, 100 * cum[round(n * p / 100)] / total) for p in range(0, 101, step)]


def top_share(counts, share=TOP_SHARE):
    v = sorted(counts, reverse=True)
    k = round(len(v) * share)
    return k, sum(v[:k]), sum(v[:k]) / sum(v)


def gini(counts):
    """Gini coefficient (0 = all proteins have the same number of pairs)."""
    v = sorted(counts)
    n, total = len(v), sum(v)
    return sum((2 * i - n - 1) * x for i, x in enumerate(v, start=1)) / (n * total)


def readable_name(name):
    """PANTHER names are upper case: sentence case, keeping codes such as P450."""
    text = name.lower()
    for pattern, repl in [(r"\bp450\b", "P450"), (r"\batp\b", "ATP"), (r"\bcamp\b", "cAMP"),
                          (r"\b(\d+[a-z]\d*)\b", lambda m: m.group(1).upper()),
                          (r"\b([a-z])$", lambda m: m.group(1).upper())]:
        text = re.sub(pattern, repl, text)
    if not text or text.startswith("cAMP"):
        return text
    return text[0].upper() + text[1:]


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gaf", required=True, help="HUMAN-uniprot.gaf.gz")
    ap.add_argument("--panther", required=True, help="PTHR19.0_human.txt")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()
    out = Path(args.outdir)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(parents=True, exist_ok=True)

    goa, reactome, symbols = read_gaf(args.gaf)
    family, family_names = read_panther(args.panther)
    sets = {"GOA": goa, "Reactome": reactome}
    counts = {k: [len(s) for s in d.values()] for k, d in sets.items()}

    # 1. Concentration curves
    curves = {k: concentration_curve(v) for k, v in counts.items()}
    with open(out / "tables/13_concentration.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["protein_share_pct", "goa_pair_share_pct", "reactome_pair_share_pct"])
        for (p, g), (_, r) in zip(curves["GOA"], curves["Reactome"]):
            w.writerow([p, f"{g:.2f}", f"{r:.2f}"])

    # 2. PANTHER families
    pairs_by_fam = {k: Counter() for k in sets}
    prots_by_fam = {k: Counter() for k in sets}
    for k, d in sets.items():
        for prot, terms in d.items():
            fam = family.get(prot, NO_FAMILY)
            pairs_by_fam[k][fam] += len(terms)
            prots_by_fam[k][fam] += 1
    total = {k: sum(v) for k, v in counts.items()}
    ranked = [f for f, _ in pairs_by_fam["Reactome"].most_common() if f != NO_FAMILY]
    rows = []
    for rank, fam in enumerate(ranked + [NO_FAMILY], start=1):
        rs = 100 * pairs_by_fam["Reactome"][fam] / total["Reactome"]
        gs = 100 * pairs_by_fam["GOA"][fam] / total["GOA"]
        rows.append({
            "rank": rank if fam != NO_FAMILY else "",
            "panther_family": fam,
            "family_name": family_names.get(fam, "(no PANTHER family)"),
            "reactome_pairs": pairs_by_fam["Reactome"][fam],
            "reactome_proteins": prots_by_fam["Reactome"][fam],
            "reactome_pair_share_pct": f"{rs:.2f}",
            "goa_pairs": pairs_by_fam["GOA"][fam],
            "goa_proteins": prots_by_fam["GOA"][fam],
            "goa_pair_share_pct": f"{gs:.2f}",
            "ratio_reactome_vs_goa": f"{rs / gs:.1f}" if gs else "",
        })
    with open(out / "tables/13_families.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    # 3. Summary
    summary = []
    for k, d in sets.items():
        n_top, pairs_top, share = top_share(counts[k])
        top_prot = max(d, key=lambda p: len(d[p]))
        summary += [
            (k, "proteins", len(d)),
            (k, "pairs", total[k]),
            (k, "top10pct_proteins", n_top),
            (k, "top10pct_pairs", pairs_top),
            (k, "top10pct_pair_share_pct", f"{100 * share:.1f}"),
            (k, "median_pairs_per_protein", statistics.median(counts[k])),
            (k, "max_pairs_per_protein", len(d[top_prot])),
            (k, "max_protein", f"{top_prot} ({symbols.get(top_prot, '')})"),
            (k, "gini", f"{gini(counts[k]):.3f}"),
            (k, "panther_families", len([f for f in pairs_by_fam[k] if f != NO_FAMILY])),
            (k, "no_family_proteins", prots_by_fam[k][NO_FAMILY]),
            (k, "no_family_pair_share_pct",
             f"{100 * pairs_by_fam[k][NO_FAMILY] / total[k]:.1f}"),
        ]
    top_fams = ranked[:N_TOP_FAMILIES]
    summary.append(("Reactome", "top10_families_pair_share_pct",
                    f"{sum(100 * pairs_by_fam['Reactome'][f] / total['Reactome'] for f in top_fams):.1f}"))
    with open(out / "tables/13_summary.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["set", "indicator", "value"])
        w.writerows(summary)

    # 4. Figure
    plt.rcParams.update({"font.size": 10, "text.color": COLOR_TEXT,
                         "axes.labelcolor": COLOR_TEXT, "xtick.color": COLOR_SECONDARY,
                         "ytick.color": COLOR_SECONDARY, "axes.edgecolor": COLOR_GRID})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.2),
                                   gridspec_kw={"width_ratios": [1, 1.25]})

    # Left: concentration curves
    ax1.plot([0, 100], [0, 100], color=COLOR_SECONDARY, lw=1, ls="--")
    ax1.text(62, 55, "equal distribution", color=COLOR_SECONDARY, rotation=38, fontsize=9)
    for k, color in [("GOA", COLOR_GOA), ("Reactome", COLOR_REACTOME)]:
        xs, ys = zip(*curves[k])
        ax1.plot(xs, ys, color=color, lw=2, label=f"{'All GOA' if k == 'GOA' else 'Reactome (C1)'}")
        y10 = dict(curves[k])[10]
        ax1.plot([10], [y10], "o", ms=7, color=color, mec="white", mew=2, zorder=3)
        if k == "GOA":
            ax1.text(8.5, y10 + 2, f"{y10:.0f} %", color=COLOR_TEXT, fontsize=9,
                     ha="right", va="bottom")
        else:
            ax1.text(12, y10 - 2.5, f"{y10:.0f} %", color=COLOR_TEXT, fontsize=9,
                     ha="left", va="center")
    ax1.axvline(10, color=COLOR_GRID, lw=1, zorder=0)
    ax1.set_xlim(0, 100)
    ax1.set_ylim(0, 100)
    ax1.set_xlabel("Share of proteins, most annotated first (%)")
    ax1.set_ylabel("Cumulative share of pairs (%)")
    ax1.set_title("Concentration of GO BP pairs on proteins", loc="left", fontsize=11)
    ax1.grid(color=COLOR_GRID, lw=0.6)
    ax1.legend(frameon=False, loc="lower right")
    for s in ("top", "right"):
        ax1.spines[s].set_visible(False)

    # Right: top 10 families, Reactome share vs GOA share
    labels, rs, gs = [], [], []
    for fam in top_fams:
        name = readable_name(family_names.get(fam, fam))
        labels.append(f"{name[:34]}{'…' if len(name) > 34 else ''}\n{fam}")
        rs.append(100 * pairs_by_fam["Reactome"][fam] / total["Reactome"])
        gs.append(100 * pairs_by_fam["GOA"][fam] / total["GOA"])
    y = range(len(top_fams))[::-1]
    h = 0.38
    ax2.barh([i + h / 2 + 0.01 for i in y], rs, height=h, color=COLOR_REACTOME,
             label="Share of Reactome pairs")
    ax2.barh([i - h / 2 - 0.01 for i in y], gs, height=h, color=COLOR_GOA,
             label="Share of all GOA pairs")
    for i, r, g in zip(y, rs, gs):
        ax2.text(r + 0.04, i + h / 2, f"{r:.1f} %  (×{r / g:.0f})", va="center",
                 fontsize=8, color=COLOR_TEXT)
    ax2.set_yticks(list(y))
    ax2.set_yticklabels(labels, fontsize=8)
    ax2.set_xlabel("Share of pairs (%)")
    ax2.set_xlim(0, max(rs) * 1.35)
    ax2.set_title(f"Top {N_TOP_FAMILIES} PANTHER families by Reactome pairs",
                  loc="left", fontsize=11)
    ax2.grid(axis="x", color=COLOR_GRID, lw=0.6)
    ax2.set_axisbelow(True)
    ax2.legend(frameon=False, loc="lower right", fontsize=9)
    for s in ("top", "right"):
        ax2.spines[s].set_visible(False)

    fig.tight_layout()
    fig.savefig(out / "figures/13_concentration.png", dpi=200)

    for row in summary:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
