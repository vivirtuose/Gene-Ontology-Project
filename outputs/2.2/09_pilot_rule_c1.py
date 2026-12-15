#!/usr/bin/env python3
"""Task 2.2 - C1 rule (Reactome) and sampling of the 50 pilot pairs.

The script reads the human GAF, classifies every GO BP line with the C1 rule
applied to Reactome, groups the lines into (protein, GO term) pairs, then
samples 50 pairs at random (fixed seed) for manual checking.

C1 rule applied to Reactome (see rule_C1.md):
    R1: assigned_by (column 15) is "Reactome"                          -> C1
    R2: otherwise, a reference in column 6 starts with "Reactome:"      -> C1
    (case-insensitive; references are separated by "|")

Pair status:
    C1_exclusive: all lines of the pair are C1
    C1_shared:    some, but not all, lines of the pair are C1
    non_C1:       no C1 line

Usage:
    python 09_pilot_rule_c1.py --gaf HUMAN-uniprot.gaf.gz \
        --obo go-basic.obo --pathways ReactomePathways.txt \
        --output 09_pilot_50_pairs.tsv
"""
import argparse
import csv
import gzip
import random
import re
from collections import Counter, defaultdict

SEED = 20261215
STRATA = [  # (stratum name, status of sampled pairs, number of pairs)
    ("S1_reactome_only", "C1_exclusive", 20),
    ("S2_reactome_plus_other", "C1_shared", 20),
    ("S3_no_reactome_reactome_protein", "non_C1", 10),
]
REACTOME_URL = "https://reactome.org/content/detail/"
QUICKGO_URL = "https://www.ebi.ac.uk/QuickGO/annotations?geneProductId={p}&goId={g}"
REACTOME_ID = re.compile(r"R-[A-Z]{3}-\d+|REACT_\d+", re.IGNORECASE)


# ---------------------------------------------------------------- C1 rule
def classify_line(assigned_by, references):
    """Return the criterion that makes the line C1 ('R1', 'R2'), or '' if not C1."""
    if assigned_by.strip().lower() == "reactome":
        return "R1"
    if any(r.strip().lower().startswith("reactome:") for r in references):
        return "R2"
    return ""


def pair_status(criteria):
    """criteria: list of the criteria of the pair's lines ('R1', 'R2' or '')."""
    n_c1 = sum(1 for c in criteria if c)
    if criteria and n_c1 == len(criteria):
        return "C1_exclusive"
    if n_c1 > 0:
        return "C1_shared"
    return "non_C1"


# ---------------------------------------------------------------- reading
def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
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
            pairs[(c[1], c[4])].append({
                "symbol": c[2], "references": refs, "evidence": c[6],
                "with_from": c[7], "assigned_by": c[14],
                "criterion": classify_line(c[14], refs),
            })
    return pairs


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


def unique(values):
    """Distinct values, in order, joined with '|'."""
    return "|".join(dict.fromkeys(v for v in values if v))


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gaf", required=True, help="HUMAN-uniprot.gaf.gz")
    ap.add_argument("--obo", help="go-basic.obo (GO term names)")
    ap.add_argument("--pathways", help="ReactomePathways.txt (pathway names)")
    ap.add_argument("--output", default="09_pilot_50_pairs.tsv")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()

    # 1. Classify every line, then every pair
    pairs = read_gaf(args.gaf)
    status = {k: pair_status([l["criterion"] for l in v]) for k, v in pairs.items()}
    c1_proteins = {p for (p, g), s in status.items() if s != "non_C1"}

    lines = [l for v in pairs.values() for l in v]
    criteria = Counter(l["criterion"] for l in lines)
    print(f"BP lines kept: {len(lines)}")
    print(f"  C1 by R1: {criteria['R1']}   C1 by R2: {criteria['R2']}")
    print(f"Pairs: {len(pairs)}  {dict(Counter(status.values()))}")

    # 2. Stratified sampling (candidates are sorted: reproducible sampling)
    rng = random.Random(args.seed)
    sample = []
    for stratum, wanted_status, n in STRATA:
        candidates = sorted(k for k, s in status.items() if s == wanted_status
                            and (wanted_status != "non_C1" or k[0] in c1_proteins))
        print(f"{stratum}: {len(candidates)} candidates, {n} sampled")
        sample += [(stratum, k) for k in rng.sample(candidates, n)]

    # 3. Write the checking table
    go_names = read_go_names(args.obo) if args.obo else {}
    pw_names = read_pathway_names(args.pathways) if args.pathways else {}
    columns = ["pair_id", "stratum", "uniprot_id", "symbol", "go_id", "go_name",
               "n_lines", "n_lines_C1", "criteria_applied", "pair_status_rule",
               "evidence_codes", "assigned_by", "references", "with_from",
               "reactome_ids_cited", "reactome_name_if_pathway",
               "reactome_url", "quickgo_url", "manual_verdict"]
    with open(args.output, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        for i, (stratum, (prot, go)) in enumerate(sample, start=1):
            ls = pairs[(prot, go)]
            ids = list(dict.fromkeys(
                x.upper() for l in ls for r in l["references"]
                if r.lower().startswith("reactome:") for x in REACTOME_ID.findall(r)))
            w.writerow([
                f"P{i:02d}", stratum, prot, ls[0]["symbol"], go, go_names.get(go, ""),
                len(ls), sum(1 for l in ls if l["criterion"]),
                unique(l["criterion"] or "none" for l in ls), status[(prot, go)],
                unique(l["evidence"] for l in ls), unique(l["assigned_by"] for l in ls),
                unique(r for l in ls for r in l["references"]),
                unique(l["with_from"] for l in ls),
                "|".join(ids),
                "|".join(pw_names.get(x, "(not a pathway)") for x in ids),
                " ".join(REACTOME_URL + x for x in ids),
                QUICKGO_URL.format(p=prot, g=go),
                "",
            ])
    print(f"{len(sample)} pairs written to {args.output}")


if __name__ == "__main__":
    main()
