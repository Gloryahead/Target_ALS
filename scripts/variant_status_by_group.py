#!/usr/bin/env python3
"""What known ALS-associated variants do the ALS and Control people carry? COUNTS ONLY (cells < --min-cell as '<N').

Two sources, kept separate because they mean different things:
  wgs_metadata  -> variants DETERMINED FROM THE SEQUENCING (status, pathogenic / VUS lists, C9orf72 and ATXN2 repeats)
  clinical_data -> variants REPORTED BY THE CLINICAL SITE (reported_<gene>_mutation, other_reported_...)
and a C9orf72 agreement table (reported vs sequencing).
People = the people in per_subject.private.tsv (the 208 sequenced subjects); group comes from that file.
A subject with several rows and more than one distinct value in a column is 'varies across rows'.
The pathogenic / VUS columns are free text: only 'any value' counts and gene-like tokens (heuristic regex) are
tabulated; individual variant strings are never printed.
Usage: python scripts/variant_status_by_group.py per_subject.private.tsv wgs_metadata.csv clinical_data.csv [--out-csv f.csv]
"""
import argparse
import csv
import re
from collections import Counter, defaultdict

WGS_CAT = ["als_associated_genomic_variants_status", "c9orf72_pathogenic_repeat_expansion",
           "atxn2_pathogenic_repeat_expansion"]
WGS_TXT = ["als_associated_genomic_variants_pathogenic", "als_associated_genomic_variants_vus"]
GENE = re.compile(r"\b[A-Z][A-Z0-9]{2,7}\b")
AA = re.compile(r"^[A-Z]\d+[A-Z]$")


def read_by_subject(path, cols):
    d = defaultdict(lambda: defaultdict(set))
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh)
        miss = [c for c in ["subject_id"] + cols if c not in (rd.fieldnames or [])]
        if miss:
            raise SystemExit(f"{path}: missing columns {miss}")
        for r in rd:
            for c in cols:
                v = (r[c] or "").strip()
                if v:
                    d[r["subject_id"]][c].add(v)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("per_subject")
    ap.add_argument("wgs_metadata")
    ap.add_argument("clinical")
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--out-csv", default="")
    a = ap.parse_args()

    grp = {}
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            grp[r["subject_id"]] = r["group"]
    with open(a.clinical, newline="") as fh:
        rep_cols = [c for c in csv.DictReader(fh).fieldnames if c.startswith("reported_") and c.endswith("_mutation")]
    other_col = "other_reported_als_associated_genomic_variants"
    wgs = read_by_subject(a.wgs_metadata, WGS_CAT + WGS_TXT)
    cli = read_by_subject(a.clinical, rep_cols + [other_col])

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    out = []
    groups = ("ALS", "Control")
    people = {g: [s for s in grp if grp[s] == g] for g in groups}

    def table(title, src, cols):
        print(f"\n=== {title} ===")
        for c in cols:
            vals = {g: Counter() for g in groups}
            for g in groups:
                for s in people[g]:
                    v = src[s][c] if s in src else set()
                    vals[g]["(no value)" if not v else (next(iter(v)) if len(v) == 1 else "varies across rows")] += 1
            labels = sorted(set().union(*[set(vals[g]) for g in groups]))
            print(f"\n{c}\t" + "\t".join(f"{g} (n={len(people[g])})" for g in groups))
            for lab in labels:
                print(f"  {lab}\t" + "\t".join(cell(vals[g][lab]) for g in groups))
                for g in groups:
                    out.append([title, c, lab, g, cell(vals[g][lab])])

    table("SEQUENCING-DERIVED (wgs_metadata)", wgs, WGS_CAT)
    table("REPORTED BY CLINICAL SITE (clinical_data)", cli, rep_cols)

    print("\n=== free-text columns: people with any value, and gene-like tokens (heuristic) ===")
    for src, cols, name in ((wgs, WGS_TXT, "wgs_metadata"), (cli, [other_col], "clinical_data")):
        for c in cols:
            for g in groups:
                any_v, tok = 0, Counter()
                for s in people[g]:
                    v = src[s][c] if s in src else set()
                    if v:
                        any_v += 1
                        t = {x for val in v for x in GENE.findall(val) if not AA.match(x)}
                        tok.update(t)
                print(f"{name}.{c} [{g}]: people with a value = {cell(any_v)} of {len(people[g])}")
                top = [(k, n) for k, n in tok.most_common(15) if n >= a.min_cell]
                if top:
                    print("   gene-like tokens (>= %d people): %s" % (a.min_cell, ", ".join(f"{k}:{n}" for k, n in top)))
                out.append([name, c, "any value", g, cell(any_v)])

    print("\n=== C9orf72: clinical report vs sequencing (people) ===")
    xt = defaultdict(Counter)
    for g in groups:
        for s in people[g]:
            r = next(iter(cli[s]["reported_c9orf72_mutation"]), "(no value)") if s in cli else "(no value)"
            q = next(iter(wgs[s]["c9orf72_pathogenic_repeat_expansion"]), "(no value)") if s in wgs else "(no value)"
            xt[g][(r, q)] += 1
    for g in groups:
        print(f"[{g}] (reported, sequencing) -> n")
        for k, n in sorted(xt[g].items()):
            print(f"   {k[0]}\t{k[1]}\t{cell(n)}")
            out.append(["C9orf72 reported vs sequencing", f"{k[0]} | {k[1]}", "", g, cell(n)])

    if a.out_csv:
        with open(a.out_csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["source", "column", "value", "group", "n_people"])
            w.writerows(out)
        print(f"\nwrote {a.out_csv} (counts only)")


if __name__ == "__main__":
    main()
