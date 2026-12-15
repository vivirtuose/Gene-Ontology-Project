"""Protein -> GO term -> cited Reactome event -> parent -> grandparent -> ... -> top-level pathway.

Uses only the local files in data/ (no internet request):
  data/reactome/gene_association.reactome.gz   (protein, GO term, cited event) annotations
  data/reactome/ReactomePathwaysRelation.txt   parent -> child links between pathways
  data/reactome/ReactomePathways.txt           pathway names
  data/go/go-basic.obo                         GO term names
  data/go/HUMAN-uniprot.gaf.gz                 all GO annotations of human proteins (GOA)

Method: start from the annotations of the Reactome GAF (one per protein, GO term and
cited event), then join ReactomePathwaysRelation (child -> parent) once per level, as
long as a parent exists. A pathway with several parents gives several rows (one per path).

Column goa_support: each (protein, GO term) pair is looked up in the GOA human GAF, which
holds the annotations of all sources; its column assigned_by tells who made each line.
  reactome_only        only Reactome gives this pair: the GO annotation is a pure copy
  also_other_sources   at least one other source gives the same pair
  not_in_goa           the pair is not in the GOA file (version gap)

Limitation: events absent from ReactomePathways.txt (reactions...) are described in no
local file: no name, no parent. They are kept with event_type = not_in_pathway_files.

Output: outputs/3.1/go_lignees.tsv (see outputs/3.1/README.md)
Usage : python scripts/analyses/go_lignees.py
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "outputs" / "1.3"))
from config import CHEMINS, OUTPUTS  # noqa: E402

# 1. Annotations (protein, GO term, cited event): BP, human, no NOT
gaf = pd.read_csv(CHEMINS["gaf_reactome"], sep="\t", comment="!", header=None, dtype=str)
gaf = gaf[(gaf[8] == "P") & (gaf[12] == "taxon:9606") & ~gaf[3].fillna("").str.contains("NOT")]
table = pd.DataFrame({"protein": gaf[1], "protein_entry": gaf[2], "go_id": gaf[4],
                      "event": gaf[5].str.removeprefix("REACTOME:")}).drop_duplicates()
n_annotations = len(table)

# 2. Climb the tree: one join with ReactomePathwaysRelation per level, while a parent exists
rel = pd.read_csv(CHEMINS["reactome_relations"], sep="\t", header=None, names=["parent", "child"])
column, level = "event", 1
while True:
    nxt = f"parent_{level}"
    table = table.merge(rel.rename(columns={"child": column, "parent": nxt}), on=column, how="left")
    if table[nxt].isna().all():
        table = table.drop(columns=nxt)
        break
    column, level = nxt, level + 1
ids = ["event"] + [c for c in table.columns if c.startswith("parent_")]

# 3. Event type, number of paths, depth and top-level pathway (only for pathways in the files)
pathways = pd.read_csv(CHEMINS["reactome_pathways"], sep="\t", header=None, names=["id", "name", "species"])
names = dict(zip(pathways["id"], pathways["name"]))
is_pathway = table["event"].isin(names)
table.insert(table.columns.get_loc("event") + 1, "event_type",
             is_pathway.map({True: "pathway", False: "not_in_pathway_files"}))
table.insert(table.columns.get_loc("event_type") + 1, "n_paths",
             table.groupby(["protein", "go_id", "event"])["event"].transform("size"))
table["depth"] = table[ids].notna().sum(axis=1).where(is_pathway).astype("Int64")
table["top_level_pathway"] = table[ids].ffill(axis=1).iloc[:, -1].where(is_pathway)

# 4. Support in GOA: who else gives the same (protein, GO term) pair? (BP, no NOT)
goa = pd.read_csv(CHEMINS["gaf_goa_humain"], sep="\t", comment="!", header=None, dtype=str,
                  usecols=[1, 3, 4, 6, 8, 14], names=["protein", "qualifier", "go_id", "evidence",
                                                     "aspect", "assigned_by"])
goa = goa[(goa["aspect"] == "P") & ~goa["qualifier"].fillna("").str.contains("NOT")]
in_goa = pd.MultiIndex.from_frame(goa[["protein", "go_id"]])
by_other = pd.MultiIndex.from_frame(goa.loc[goa["assigned_by"] != "Reactome", ["protein", "go_id"]])
pair = pd.MultiIndex.from_frame(table[["protein", "go_id"]])
table["goa_support"] = "not_in_goa"
table.loc[pair.isin(in_goa), "goa_support"] = "reactome_only"
table.loc[pair.isin(by_other), "goa_support"] = "also_other_sources"

# 5. Readable names (go-basic.obo for GO terms, ReactomePathways.txt for pathways)
go_names, current = {}, None
with open(CHEMINS["go_basic"], encoding="utf-8") as f:
    for line in f:
        if line.startswith("id: GO:"):
            current = line[4:].strip()
        elif line.startswith("name: ") and current:
            go_names.setdefault(current, line[6:].strip())
table.insert(table.columns.get_loc("go_id") + 1, "go_name", table["go_id"].map(go_names))
for c in ids + ["top_level_pathway"]:
    table.insert(table.columns.get_loc(c) + 1, f"{c}_name", table[c].map(names))

table.insert(table.columns.get_loc("go_name") + 1, "goa_support", table.pop("goa_support"))

output = OUTPUTS / "3.1" / "go_lignees.tsv"
output.parent.mkdir(parents=True, exist_ok=True)
table.sort_values(["protein", "go_name", "event"]).to_csv(output, sep="\t", index=False)
print(f"{n_annotations} annotations, {table['protein'].nunique()} proteins, "
      f"{table['event'].nunique()} events -> {len(table)} rows -> {output}")
print(table.drop_duplicates("event")["event_type"].value_counts().to_string())
print("(protein, GO term) pairs by support:",
      table.drop_duplicates(["protein", "go_id"])["goa_support"].value_counts().to_dict())
