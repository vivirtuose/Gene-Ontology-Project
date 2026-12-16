#!/usr/bin/env python3
"""C3 rule (shared publication, Reactome) and sampling of the 50 pilot pairs.

C3 rule: a GO BP line of the GAF cites a PMID (column 6) that Reactome also cites
for the SAME protein. Three levels, reported separately:
    N1  reactions in which the protein participates      -> main rule
    N2  lowest-level pathways of the protein             -> sensitivity
    N3  all other pathways above them in the hierarchy   -> sensitivity

Pair status (main rule, N1):
    C3_exclusive:  all lines of the pair share a PMID at N1
    C3_shared:     some, but not all, lines do
    non_C3:        no line does, although the pair has at least one PMID
    not_evaluable: no line of the pair cites a PMID

C1 pairs are never sampled.

Usage:
    python 10_pilot_rule_c3.py --gaf HUMAN-uniprot.gaf.gz \
        --reactions UniProt2ReactomeReactions.txt \
        --lowest UniProt2Reactome.txt \
        --all-levels UniProt2Reactome_All_Levels.txt \
        --pmids ReactionPMIDS.txt \
        --obo go-basic.obo --output 10_pilot_50_pairs_C3.tsv
"""
import argparse
import csv
import gzip
import random
import re
from collections import Counter, defaultdict

SEED = 20261215
LEVELS = ("N1", "N2", "N3")
PMID = re.compile(r"PMID:(\d+)$", re.IGNORECASE)


def open_text(path):
    opener = gzip.open if path.endswith(".gz") else open
    return opener(path, "rt", encoding="utf-8")


# ---------------------------------------------------------------- C1 (same as task 2.2)
def is_c1(assigned_by, references):
    return (assigned_by.strip().lower() == "reactome"
            or any(r.lower().startswith("reactome:") for r in references))


# ---------------------------------------------------------------- reading
def read_gaf(path):
    """Same filters as for C1. Return {(uniprot_id, go_id): [lines]}."""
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
                "symbol": c[2], "evidence": c[6], "assigned_by": c[14],
                "pmids": {m.group(1) for r in refs if (m := PMID.match(r))},
                "c1": is_c1(c[14], refs),
            })
    return pairs


def read_mapping(path):
    """UniProt2Reactome*: accession, stable id, url, name, evidence, species."""
    ids, names = defaultdict(set), {}
    with open_text(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 6 and c[5] == "Homo sapiens":
                ids[c[0].split("-")[0]].add(c[1])  # isoform -> canonical accession
                names[c[1]] = c[3]
    return ids, names


def read_pmids(paths):
    """Tab-separated files: Reactome stable id, PMID."""
    refs = defaultdict(set)
    for path in paths:
        with open_text(path) as f:
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) >= 2:
                    pmid = c[1].upper().replace("PMID:", "").strip()
                    if pmid.isdigit():
                        refs[c[0].strip()].add(pmid)
    return refs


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


def protein_index(mapping, refs):
    """{protein: {pmid: {reactome ids citing it}}}"""
    index = defaultdict(lambda: defaultdict(set))
    for prot, ids in mapping.items():
        for rid in ids:
            for pmid in refs.get(rid, ()):
                index[prot][pmid].add(rid)
    return index


# ---------------------------------------------------------------- C3 rule
def pair_status(lines):
    if not any(l["pmids"] for l in lines):
        return "not_evaluable"
    n = sum(1 for l in lines if l["shared"]["N1"])
    if n == len(lines):
        return "C3_exclusive"
    return "C3_shared" if n else "non_C3"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("gaf", "reactions", "lowest", "all-levels"):
        ap.add_argument(f"--{name}", required=True)
    ap.add_argument("--pmids", required=True, nargs="+",
                    help="one or more 'stable id <tab> PMID' files")
    ap.add_argument("--obo")
    ap.add_argument("--exclude", help="TSV of pairs to exclude (e.g. the C1 pilot)")
    ap.add_argument("--max-proteins", type=int,
                    help="ignore PMIDs cited for more than this many proteins in GOA BP")
    ap.add_argument("--output", default="10_pilot_50_pairs_C3.tsv")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()

    pairs = read_gaf(args.gaf)
    reactions, names = read_mapping(args.reactions)
    lowest, low_names = read_mapping(args.lowest)
    every, all_names = read_mapping(args.all_levels)
    names.update(low_names)
    names.update(all_names)
    refs = read_pmids(args.pmids)

    # Which kinds of objects do the PMID files really cover?
    for label, mapping in (("reactions", reactions), ("lowest pathways", lowest),
                           ("all pathways", every)):
        ids = set().union(*mapping.values()) if mapping else set()
        print(f"{label}: {len(ids & refs.keys())}/{len(ids)} have at least one PMID")

    higher = {p: ids - lowest.get(p, set()) for p, ids in every.items()}
    indexes = {"N1": protein_index(reactions, refs),
               "N2": protein_index(lowest, refs),
               "N3": protein_index(higher, refs)}

    # Proteins per PMID, to spot high-throughput publications
    prots = defaultdict(set)
    for (p, _), lines in pairs.items():
        for l in lines:
            for m in l["pmids"]:
                prots[m].add(p)
    sizes = sorted(len(v) for v in prots.values())
    if sizes:
        q = {x: sizes[int(x / 100 * (len(sizes) - 1))] for x in (50, 90, 99)}
        print(f"Proteins per PMID: median {q[50]}, P90 {q[90]}, P99 {q[99]}, max {sizes[-1]}")
    massive = ({m for m, v in prots.items() if len(v) > args.max_proteins}
               if args.max_proteins else set())
    print(f"PMIDs ignored as massive: {len(massive)}")

    for (prot, _), lines in pairs.items():
        for l in lines:
            usable = l["pmids"] - massive
            l["shared"] = {n: usable & indexes[n].get(prot, {}).keys() for n in LEVELS}

    status = {k: pair_status(v) for k, v in pairs.items()}
    print(f"Pairs: {len(pairs)}  {dict(Counter(status.values()))}")
    for n in LEVELS:
        k = sum(1 for v in pairs.values() if any(l["shared"][n] for l in v))
        print(f"  pairs sharing a PMID at {n}: {k}")

    excluded = set()
    if args.exclude:
        with open(args.exclude, encoding="utf-8") as f:
            excluded = {(r["uniprot_id"], r["go_id"])
                        for r in csv.DictReader(f, delimiter="\t")}

    # Stratified sampling among non-C1 pairs
    strata = {"S1_shared_at_reaction": [], "S2_shared_at_pathway_only": [],
              "S3_no_shared_pmid": []}
    for k in sorted(pairs):
        lines, prot = pairs[k], k[0]
        if k in excluded or any(l["c1"] for l in lines):
            continue
        if any(l["shared"]["N1"] for l in lines):
            strata["S1_shared_at_reaction"].append(k)
        elif any(l["shared"]["N2"] or l["shared"]["N3"] for l in lines):
            strata["S2_shared_at_pathway_only"].append(k)
        elif any(l["pmids"] for l in lines) and any(prot in indexes[n] for n in LEVELS):
            strata["S3_no_shared_pmid"].append(k)

    rng = random.Random(args.seed)
    sample = []
    for (stratum, candidates), n in zip(strata.items(), (20, 20, 10)):
        take = min(n, len(candidates))
        print(f"{stratum}: {len(candidates)} candidates, {take} sampled"
              + ("  <-- WARNING: fewer than planned" if take < n else ""))
        sample += [(stratum, k) for k in rng.sample(candidates, take)]

    go_names = read_go_names(args.obo) if args.obo else {}
    columns = ["pair_id", "stratum", "uniprot_id", "symbol", "go_id", "go_name",
               "n_lines", "pair_status_rule", "evidence_codes", "assigned_by",
               "goa_pmids", "max_proteins_per_pmid"]
    for n in LEVELS:
        columns += [f"C3_{n}", f"shared_pmids_{n}", f"reactome_objects_{n}"]
    columns += ["pubmed_urls", "manual_verdict", "manual_reason"]

    with open(args.output, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        for i, (stratum, (prot, go)) in enumerate(sample, start=1):
            ls = pairs[(prot, go)]
            pmids = sorted(set().union(*(l["pmids"] for l in ls)))
            row = [f"P{i:02d}", stratum, prot, ls[0]["symbol"], go, go_names.get(go, ""),
                   len(ls), status[(prot, go)],
                   "|".join(dict.fromkeys(l["evidence"] for l in ls)),
                   "|".join(dict.fromkeys(l["assigned_by"] for l in ls)),
                   "|".join(pmids), max((len(prots[m]) for m in pmids), default=0)]
            seen = set()
            for n in LEVELS:
                shared = sorted(set().union(*(l["shared"][n] for l in ls)))
                seen.update(shared)
                objs = sorted({r for m in shared for r in indexes[n][prot][m]})
                row += [int(bool(shared)), "|".join(shared),
                        "|".join(f"{r} {names.get(r, '')}" for r in objs)]
            row += [" ".join(f"https://pubmed.ncbi.nlm.nih.gov/{m}/" for m in sorted(seen)),
                    "", ""]
            w.writerow(row)
    print(f"{len(sample)} pairs written to {args.output}")


if __name__ == "__main__":
    main()