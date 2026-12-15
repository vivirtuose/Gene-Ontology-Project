"""Summary figure of outputs/3.1/go_lignees.tsv.

A. How Reactome makes a GO annotation (the G6PI example, read from the table)
B. At which level of the Reactome tree the cited event sits (annotations by depth)
C. Circularity: is Reactome the only source of the (protein, GO term) pair in GOA?

Output: outputs/3.1/go_lignees_summary.png
Usage : python scripts/analyses/figure_go_lignees.py   (after go_lignees.py)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "outputs" / "1.3"))
from config import OUTPUTS  # noqa: E402

REACTOME, GO = "#257de0", "#f47230"          # categorical slots 1 and 2 of the reference palette
REACTOME_LIGHT, GO_LIGHT = "#dbeafb", "#fde3d6"
OTHER, MISSING = "#a6a6a6", "#d9d9d9"        # neutral grays
TEXT, TEXT_2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": TEXT,
                     "axes.labelcolor": TEXT_2, "xtick.color": TEXT_2, "ytick.color": TEXT_2})

table = pd.read_csv(OUTPUTS / "3.1" / "go_lignees.tsv", sep="\t")
annotations = (table.groupby(["protein", "go_id", "event"], as_index=False)
               .agg(depth=("depth", "min"), event_type=("event_type", "first")))
pairs = table.drop_duplicates(["protein", "go_id"])


def num(x):
    """Thousands separated by a space: 3 092."""
    return f"{x:,}".replace(",", " ")


def box(ax, x, y, w, h, text, face, edge, color=TEXT, weight="normal", size=9.5):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.012",
                                facecolor=face, edgecolor=edge, linewidth=1.2))
    ax.text(x, y, text, ha="center", va="center", color=color, fontsize=size, weight=weight)


def arrow(ax, start, end, color, label=None, label_xy=None, style="-|>", ls="-"):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle=style, mutation_scale=12, color=color,
                                 linewidth=1.4, linestyle=ls, shrinkA=0, shrinkB=0))
    if label:
        ax.text(*label_xy, label, ha="center", va="center", fontsize=8.5, color=TEXT_2,
                bbox=dict(facecolor="white", edgecolor="none", pad=1))


fig = plt.figure(figsize=(17, 7))
grid = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], wspace=0.28, left=0.02, right=0.98,
                        top=0.80, bottom=0.12)
fig.text(0.02, 0.95, "Reactome GO Biological Process annotations of human proteins",
         fontsize=16, weight="bold")
fig.text(0.02, 0.905, f"{num(len(annotations))} annotations · {num(table['protein'].nunique())} proteins · "
         f"{table['event'].nunique()} Reactome events · source: go_lignees.tsv (Reactome v98, GOA 2026-07)",
         fontsize=10.5, color=TEXT_2)

# A. Mechanism, on the G6PI example taken from the table
ax = fig.add_subplot(grid[0])
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
ax.set_title("A. How Reactome makes a GO annotation", loc="left", fontsize=12.5, weight="bold", pad=12)
row = table[(table["protein"] == "P06744") & (table["go_id"] == "GO:0061621")].iloc[0]
lineage = [row[f"parent_{k}_name"] for k in (3, 2, 1)] + [row["event_name"]]
lineage[1] = "Metabolism of carbohydrates…"
ax.text(0.27, 0.965, "Reactome tree", ha="center", fontsize=10, color=REACTOME, weight="bold")
ys = [0.88, 0.75, 0.62, 0.49]
for k, (name, y) in enumerate(zip(lineage, ys)):
    last = k == len(lineage) - 1
    box(ax, 0.27, y, 0.44, 0.09, f"{name}\ndepth {k + 1}", REACTOME if last else REACTOME_LIGHT,
        REACTOME, color="white" if last else TEXT, weight="bold" if last else "normal")
    if k:
        arrow(ax, (0.27, ys[k - 1] - 0.045), (0.27, y + 0.045), REACTOME)
ax.text(0.79, 0.62, "GO", ha="center", fontsize=10, color=GO, weight="bold")
box(ax, 0.79, 0.49, 0.36, 0.09, f"{row['go_name']}\n{row['go_id']}", GO, GO, color="white", weight="bold")
arrow(ax, (0.49, 0.49), (0.61, 0.49), TEXT_2, "translated\ninto", (0.55, 0.555))
box(ax, 0.53, 0.22, 0.40, 0.09, f"G6PI ({row['protein']})\nglucose-6-phosphate isomerase",
    "white", TEXT_2)
arrow(ax, (0.40, 0.265), (0.30, 0.445), REACTOME, "is in", (0.31, 0.355))
arrow(ax, (0.66, 0.265), (0.76, 0.445), GO, "receives", (0.75, 0.355))
ax.text(0.5, 0.055, "One Reactome decision (“G6PI is in Glycolysis”) appears in Reactome AND in GO:\n"
        "a GO enrichment and a Reactome enrichment count it twice.",
        ha="center", va="center", fontsize=9.5, color=TEXT)

# B. Level of the cited event
ax = fig.add_subplot(grid[1])
ax.set_title("B. Where the cited event sits in the tree", loc="left", fontsize=12.5, weight="bold", pad=12)
counts = annotations.loc[annotations["event_type"] == "pathway", "depth"].value_counts().sort_index()
n_reaction = int((annotations["event_type"] != "pathway").sum())
xs = list(counts.index.astype(int)) + [counts.index.max() + 2]
heights = list(counts.values) + [n_reaction]
colors = [REACTOME] * len(counts) + [OTHER]
ax.bar(xs, heights, width=0.72, color=colors, edgecolor="white", linewidth=2)
ax.set_xticks(xs, [str(x) for x in counts.index.astype(int)] + ["reaction\n(no lineage)"])
ax.set_xlabel("depth of the cited event (1 = top-level pathway)")
ax.set_ylabel("annotations")
ax.yaxis.grid(True, color=GRID, linewidth=0.8)
ax.set_axisbelow(True)
for side in ("top", "right", "left"):
    ax.spines[side].set_visible(False)
ax.tick_params(length=0)
ax.set_ylim(0, max(heights) * 1.25)
fine = counts.loc[3:5].sum() / counts.sum()
ax.annotate("", xy=(2.6, max(heights) * 1.1), xytext=(5.4, max(heights) * 1.1),
            arrowprops=dict(arrowstyle="-", color=TEXT_2, linewidth=1))
ax.text(4, max(heights) * 1.15, f"{fine:.0%} of pathway annotations at depth 3–5",
        ha="center", fontsize=9.5, color=TEXT)
ax.text(1, counts.loc[1] + 25, f"{counts.loc[1]}", ha="center", fontsize=8.5, color=TEXT_2)
ax.text(xs[-1], n_reaction + 25, f"{n_reaction}", ha="center", fontsize=8.5, color=TEXT_2)

# C. Circularity: who gives the (protein, GO term) pair in GOA?
ax = fig.add_subplot(grid[2])
ax.set_title("C. Is Reactome the only source?", loc="left", fontsize=12.5, weight="bold", pad=12)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
ax.text(0, 0.93, f"Each of the {num(len(pairs))} (protein, GO term) pairs is looked up in the full\n"
        "GO file of human proteins (GOA). Who gives it there?",
        fontsize=9.5, color=TEXT_2, va="top")
order = [("reactome_only", "Reactome only", REACTOME, "the GO annotation is\na pure copy of Reactome"),
         ("also_other_sources", "Also other sources", OTHER, "other groups give it too;\nReactome is counted on top"),
         ("not_in_goa", "Not in GOA", MISSING, "")]
n = pairs["goa_support"].value_counts()
left, y0, h, gap = 0.0, 0.52, 0.16, 0.006
for key, label, color, note in order:
    w = n.get(key, 0) / len(pairs)
    ax.add_patch(FancyBboxPatch((left + gap / 2, y0), max(w - gap, 0.001), h,
                                boxstyle="round,pad=0,rounding_size=0.006",
                                facecolor=color, edgecolor="none"))
    if key != "not_in_goa":
        cx = left + w / 2
        ax.text(cx, y0 + h + 0.035, f"{w:.0%}", ha="center", fontsize=15, weight="bold", color=TEXT)
        ax.text(cx, y0 - 0.05, f"{label}\n{num(n[key])} pairs", ha="center",
                va="top", fontsize=10, weight="bold", color=TEXT)
        ax.text(cx, y0 - 0.16, note, ha="center", va="top", fontsize=9, color=TEXT_2)
    left += w
ax.text(0, 0.13, f"Thin light-gray end: not in GOA, {n.get('not_in_goa', 0)} pairs "
        f"({n.get('not_in_goa', 0) / len(pairs):.0%};\nthe GOA file is older than Reactome v98).\n\n"
        "Examples\n"
        "• IKBKB → MyD88-dependent TLR signaling: 1 line in GOA,\n   made by Reactome → Reactome only\n"
        "• G6PI → gluconeogenesis: 4 lines (Reactome, GO_Central,\n   Ensembl, InterPro) → also other sources",
        fontsize=8.5, color=TEXT_2, va="center")

output = OUTPUTS / "3.1" / "go_lignees_summary.png"
fig.savefig(output, dpi=200, facecolor="white")
print(output)
