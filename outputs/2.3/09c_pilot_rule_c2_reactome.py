#!/usr/bin/env python3
"""C2 rule applied to Reactome and sampling of the 50 pilot pairs.

The script reads the human GAF, keeps the annotations assigned by phylogenetic
propagation (IBA) that cite other UniProt proteins in the With/From column,
and tests whether Reactome and the IBA annotation rest on the same relation
between the annotated protein P and a cited protein M (see rule_C2_reactome.md).

Principle (exploratory rule, not documented in the project description):
    Reactome infers the pathways and reactions of other species from the human
    ones; the inferred identifiers keep the same number (R-HSA-123 -> R-MMU-123).
    An IBA annotation of P is propagated from experimental annotations of
    proteins M of the same family. If M, in another species, sits in the
    Reactome pathway that has the same number as a pathway of P, Reactome and
    the IBA annotation both rest on the relation between P and M.

Levels for a (IBA annotation of P, Reactome pathway X of P) pair:
    strong:  a cited protein M of another species is in the pathway of the same
             number as X (lowest-level pathways), and M shares at least one
             reaction number with P
    weak:    same, without a shared reaction
    non_c2:  no cited protein M matches any lowest-level pathway of P
    not_evaluable: P has no Reactome pathway, or no cited protein is known to
             Reactome
    no_iba_line: the pair has no IBA annotation, so the rule does not apply

The C1 rule is the same as in 09_pilot_rule_c1.py (kept in sync here, because
C1 is applied before C2: a pair that has a C1 line is never C2).

Usage:
    python 09c_pilot_rule_c2_reactome.py --gaf HUMAN-uniprot.gaf.gz \
        --all-levels UniProt2Reactome_All_Levels.zip \
        --lowest UniProt2Reactome.txt \
        --reactions UniProt2ReactomeReactions_txt.gz \
        --pathways ReactomePathways.txt --relation ReactomePathwaysRelation.txt \
        --obo go-basic.obo --output 09c_pilot_50_pairs_c2_reactome.tsv

The Reactome mapping files have no header: UniProt, Reactome id, URL, name,
evidence code, species. Plain, .gz and .zip files are accepted.
"""
import argparse
import csv
import gzip
import io
import random
import re
import zipfile
from collections import Counter, defaultdict

SEED = 20261215
STRATA = [  # (stratum name, level of sampled pairs, number of pairs)
    ("S1_strong", "strong", 20),
    ("S2_weak", "weak", 20),
    ("S3_non_c2_negative_control", "non_c2", 10),
]
LEVEL_ORDER = {"strong": 2, "weak": 1, "non_c2": 0}
REACTOME_URL = "https://reactome.org/content/detail/"
QUICKGO_URL = "https://www.ebi.ac.uk/QuickGO/annotations?geneProductId={p}&goId={g}"


def suffix(reactome_id):
    """Number of a Reactome id: R-MMU-123 -> 123."""
    return reactome_id.split("-")[-1]


# ---------------------------------------------------------------- C1 rule (as in 09_pilot_rule_c1.py)
def is_c1_line(assigned_by, references):
    if assigned_by.strip().lower() == "reactome":
        return True
    return any(r.strip().lower().startswith("reactome:") for r in references)


# ---------------------------------------------------------------- reading
def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        return io.TextIOWrapper(z.open(z.namelist()[0]), encoding="utf-8")
    return open(path, encoding="utf-8")


def read_gaf(path):
    """Keep human UniProtKB BP lines without the NOT qualifier.
    Return a dictionary {(uniprot_id, go_id): [lines]}."""
    pairs = defaultdict(list)
    with open_text(path) as f:
        for raw in f:
            if raw.startswith("!") or not raw.strip():
                continue
            c = raw.rstrip("\n").split("\t")
            if (c[8] != "P" or c[0] != "UniProtKB"
                    or "taxon:9606" not in c[12].split("|")
                    or "NOT" in c[3].split("|")):
                continue
            refs = [r.strip() for r in c[5].split("|") if r.strip()]
            members = [t.split(":", 1)[1].split("-")[0]
                       for t in re.split(r"[|,]", c[7]) if t.strip().startswith("UniProtKB:")]
            pairs[(c[1], c[4])].append({
                "symbol": c[2], "references": refs, "evidence": c[6],
                "with_from": c[7], "assigned_by": c[14],
                "c1": is_c1_line(c[14], refs),
                "iba": c[6] == "IBA" and c[14].strip() == "GO_Central",
                "members": [m for m in dict.fromkeys(members) if m != c[1]],
            })
    return pairs


def read_map(path):
    """Reactome mapping file -> ({uniprot: {human ids}}, {uniprot: {numbers, other species}})."""
    human, other = defaultdict(set), defaultdict(set)
    with open_text(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 6:
                continue
            prot = c[0].split("-")[0]
            if c[5] == "Homo sapiens":
                human[prot].add(c[1])
            else:
                other[prot].add(suffix(c[1]))
    return human, other


def read_go_names(path):
    names, current = {}, None
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("id: GO:"):
                current = line[4:].strip()
            elif line.startswith("name: ") and current:
                names[current] = line[6:].strip()
                current = None
    return names


def read_pathway_names(path):
    names = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 3 and c[2] == "Homo sapiens":
                names[c[0]] = c[1]
    return names


def read_parents(path):
    parents = defaultdict(list)
    with open(path, encoding="utf-8") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2 and c[0].startswith("R-HSA"):
                parents[c[1]].append(c[0])
    return parents


def top_level(pathway, parents):
    """Top-level ancestor (first parent chain, sorted for reproducibility)."""
    seen = set()
    while parents.get(pathway) and pathway not in seen:
        seen.add(pathway)
        pathway = sorted(parents[pathway])[0]
    return pathway


# ---------------------------------------------------------------- C2 rule for Reactome
def classify_line(prot, members, low_h, low_o, rx_h, rx_o, all_h, all_o):
    """Return (level, {pathway: (level, matched members)}, info)."""
    pathways = low_h.get(prot, set())
    known = [m for m in members if m in low_o or m in all_o or m in all_h or m in rx_o]
    if not pathways or not known:
        return "not_evaluable", {}, {"known": known}
    p_reactions = {suffix(r) for r in rx_h.get(prot, set())}
    per_pathway = {}
    for x in sorted(pathways):
        matched = [m for m in known if suffix(x) in low_o.get(m, set())]
        if matched:
            shared = any(rx_o.get(m, set()) & p_reactions for m in matched)
            per_pathway[x] = ("strong" if shared else "weak", matched)
    level = "non_c2"
    if per_pathway:
        level = max((v[0] for v in per_pathway.values()), key=LEVEL_ORDER.get)
    info = {"known": known,
            "human_same": any(x in all_h.get(m, set()) for m in known for x in pathways),
            "upper_only": not per_pathway and any(
                suffix(x) in all_o.get(m, set()) for m in known for x in all_h.get(prot, set())),
            "shared_reactions": sorted({s for m in known for s in rx_o.get(m, set()) & p_reactions})}
    return level, per_pathway, info


def unique(values):
    """Distinct values, in order, joined with '|'."""
    return "|".join(dict.fromkeys(v for v in values if v))


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gaf", required=True, help="HUMAN-uniprot.gaf.gz")
    ap.add_argument("--all-levels", required=True, help="UniProt2Reactome_All_Levels (.txt/.zip)")
    ap.add_argument("--lowest", required=True, help="UniProt2Reactome.txt (lowest-level pathways)")
    ap.add_argument("--reactions", required=True, help="UniProt2ReactomeReactions (.txt/.gz)")
    ap.add_argument("--pathways", help="ReactomePathways.txt (pathway names)")
    ap.add_argument("--relation", help="ReactomePathwaysRelation.txt (top-level pathway)")
    ap.add_argument("--obo", help="go-basic.obo (GO term names)")
    ap.add_argument("--output", default="09c_pilot_50_pairs_c2_reactome.tsv")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()

    all_h, all_o = read_map(args.all_levels)
    low_h, low_o = read_map(args.lowest)
    rx_h, rx_o = read_map(args.reactions)

    # 1. C1 first; C2 only on the remaining pairs
    all_pairs = read_gaf(args.gaf)
    c1_pairs = {k for k, v in all_pairs.items() if any(l["c1"] for l in v)}
    pairs = {k: v for k, v in all_pairs.items() if k not in c1_pairs}

    # 2. Classify the IBA lines, then the pairs
    pair_info = {}
    line_levels = Counter()
    for (prot, go), ls in pairs.items():
        best, per_pathway, infos, flagged = "no_iba_line", {}, [], 0
        for l in ls:
            if not l["iba"]:
                continue
            if best == "no_iba_line":
                best = "not_evaluable"
            level, pp, info = classify_line(prot, l["members"], low_h, low_o,
                                            rx_h, rx_o, all_h, all_o)
            line_levels[level] += 1
            infos.append(info)
            if level in ("strong", "weak"):
                flagged += 1
            if level == "not_evaluable":
                continue
            if best == "not_evaluable" or LEVEL_ORDER[level] > LEVEL_ORDER[best]:
                best = level
            for x, v in pp.items():
                if x not in per_pathway or LEVEL_ORDER[v[0]] > LEVEL_ORDER[per_pathway[x][0]]:
                    per_pathway[x] = v
        status = ("C2_exclusive" if flagged and flagged == len(ls)
                  else "C2_shared" if flagged else "non_C2")
        pair_info[(prot, go)] = {"level": best, "per_pathway": per_pathway,
                                 "infos": infos, "status": status}

    n_iba = sum(1 for v in all_pairs.values() for l in v if l["iba"])
    print(f"Pairs: {len(all_pairs)}   C1 (excluded from C2): {len(c1_pairs)}   "
          f"candidates: {len(pairs)}")
    print(f"IBA lines (all pairs): {n_iba}   line levels (non-C1 pairs): {dict(line_levels)}")
    print("Pair levels:", dict(Counter(v["level"] for v in pair_info.values())))

    # 3. Stratified sampling (candidates are sorted: reproducible sampling)
    rng = random.Random(args.seed)
    sample = []
    for stratum, wanted, n in STRATA:
        candidates = sorted(k for k, v in pair_info.items() if v["level"] == wanted)
        take = min(n, len(candidates))
        note = "" if take == n else f"  WARNING: fewer than {n} candidates, all taken"
        print(f"{stratum}: {len(candidates)} candidates, {take} sampled{note}")
        sample += [(stratum, k) for k in rng.sample(candidates, take)]

    # 4. Write the checking table
    go_names = read_go_names(args.obo) if args.obo else {}
    pw_names = read_pathway_names(args.pathways) if args.pathways else {}
    parents = read_parents(args.relation) if args.relation else {}
    rng_path = random.Random(f"{args.seed}-pathway")
    columns = ["pair_id", "stratum", "uniprot_id", "symbol", "go_id", "go_name", "n_lines",
               "n_lines_iba", "pair_status_rule", "evidence_codes", "assigned_by", "references",
               "with_from", "members_cited", "members_matched", "reactome_pathway_id",
               "reactome_pathway_name", "top_level_pathway", "n_lowest_pathways_of_protein",
               "shared_reaction_ids", "human_member_same_pathway", "upper_level_match_only",
               "c2_level", "reactome_url", "quickgo_url", "manual_verdict"]
    with open(args.output, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        for i, (stratum, (prot, go)) in enumerate(sample, start=1):
            ls, info = pairs[(prot, go)], pair_info[(prot, go)]
            lowest = sorted(low_h.get(prot, set()))
            matched = []
            if stratum == "S3_non_c2_negative_control":
                x = rng_path.choice(lowest) if lowest else ""
            else:
                options = sorted(k for k, v in info["per_pathway"].items() if v[0] == info["level"])
                x = rng_path.choice(options)
                matched = info["per_pathway"][x][1]
            known = unique(m for d in info["infos"] for m in d.get("known", []))
            shared = [("R-HSA-" + s) for d in info["infos"] for s in d.get("shared_reactions", [])]
            w.writerow([
                f"P{i:02d}", stratum, prot, ls[0]["symbol"], go, go_names.get(go, ""),
                len(ls), sum(1 for l in ls if l["iba"]), info["status"],
                unique(l["evidence"] for l in ls), unique(l["assigned_by"] for l in ls),
                unique(r for l in ls for r in l["references"]),
                unique(l["with_from"] for l in ls), known, "|".join(matched), x,
                pw_names.get(x, ""), pw_names.get(top_level(x, parents), "") if parents and x else "",
                len(lowest), "|".join(list(dict.fromkeys(shared))[:5]),
                "yes" if any(d.get("human_same") for d in info["infos"]) else "no",
                "yes" if any(d.get("upper_only") for d in info["infos"]) else "no",
                info["level"], REACTOME_URL + x if x else "",
                QUICKGO_URL.format(p=prot, g=go), "",
            ])
    print(f"{len(sample)} pairs written to {args.output}")


if __name__ == "__main__":
    main()
