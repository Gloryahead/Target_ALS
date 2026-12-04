#!/usr/bin/env python3
"""WGS metadata: which fields differ between a person's SAMPLES, and an optional one-row-per-person file with a STATED rule.

COUNTS ONLY on stdout (cells < --min-cell as '<N'). The optional per-person CSV has real subject IDs: it must end in
.private.csv, stays on xdisk (mode 600), is git-ignored and is never pasted into chat.

Reads wgs_metadata_full.private.csv (written by full_tables_for_people.py: one row per sample for the sequenced people,
with group and haplotype_any_set in front). Rows here are SAMPLES (sample_id), not visits; a person with a short-read
and a long-read sample has two rows. Prints:
  1) rows per person by group
  2) per column: number of people (with >= 2 samples) whose value differs between their samples
  3) short-read vs long-read agreement for people with BOTH, for the variant-status and repeat-expansion columns
Optional: --out-one-row F.private.csv --rule sr|lr   -> the short-read (or long-read) sample's row; if the person has no
sample of that type, their other sample's row is used and row_rule says so.
Usage: python scripts/wgs_samples.py wgs_metadata_full.private.csv [--out-one-row out.private.csv --rule sr]
"""
import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

AGREE = ["als_associated_genomic_variants_status", "c9orf72_pathogenic_repeat_expansion",
         "atxn2_pathogenic_repeat_expansion", "sex_from_genotype"]


def kind(r):
    t = (r.get("sequencing_type") or "").upper()
    return "sr" if t.startswith("SR") else ("lr" if t.startswith("LR") else "other")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("wgs_full")
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--out-one-row", default="")
    ap.add_argument("--rule", choices=["sr", "lr"], default="sr")
    a = ap.parse_args()

    with open(a.wgs_full, newline="") as fh:
        rd = csv.DictReader(fh)
        fields = rd.fieldnames
        rows = list(rd)
    for need in ("subject_id", "sample_id", "sequencing_type", "group"):
        if need not in fields:
            sys.exit(f"missing column {need}")
    by = defaultdict(list)
    for r in rows:
        by[r["subject_id"]].append(r)

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    multi = {s: v for s, v in by.items() if len(v) > 1}
    print(f"rows (samples): {len(rows)}; people: {len(by)}; people with >= 2 samples: {len(multi)}")

    print("\n== 1) samples per person, by group ==")
    for g in sorted({r['group'] for r in rows}):
        c = Counter(len(v) for v in by.values() if v[0]["group"] == g)
        print(g, "samples->people:", ", ".join(f"{k}:{cell(n)}" for k, n in sorted(c.items())))

    print("\n== 2) people whose value differs between their samples (of the people with >= 2 samples) ==")
    skip = {"group", "haplotype_any_set", "subject_id", "sample_id", "ingestion_date"}
    for c in fields:
        if c in skip:
            continue
        n = sum(1 for v in multi.values() if len({(r[c] or "").strip() for r in v}) > 1)
        if n:
            print(f"  {c}\t{cell(n)}")
    print("  (columns not listed never differ between a person's samples)")

    print("\n== 3) short-read vs long-read, people with BOTH (value in SR sample -> value in LR sample) ==")
    both = {s: ({k: r for r in reversed(v) for k in [kind(r)]}) for s, v in by.items()}
    both = {s: d for s, d in both.items() if "sr" in d and "lr" in d}
    print(f"people with both a short-read and a long-read sample: {len(both)}")
    for c in AGREE:
        if c not in fields:
            continue
        tr = Counter(((d["sr"][c] or "(empty)"), (d["lr"][c] or "(empty)")) for d in both.values())
        print(f"  {c}")
        for (x, y), n in sorted(tr.items()):
            print(f"     SR {x}  ->  LR {y}\t{cell(n)}")

    if a.out_one_row:
        if not a.out_one_row.endswith(".private.csv"):
            sys.exit("output name must end in .private.csv")
        want, other = a.rule, ("lr" if a.rule == "sr" else "sr")
        with open(a.out_one_row, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(fields + ["n_samples", "row_rule"])
            for s in sorted(by, key=lambda x: (by[x][0]["group"], x)):
                v = by[s]
                pick = next((r for r in v if kind(r) == want), None)
                rule = f"{want} sample"
                if pick is None:
                    pick, rule = v[0], f"no {want} sample; used {kind(v[0])} sample"
                w.writerow([pick[c] for c in fields] + [len(v), rule])
        os.chmod(a.out_one_row, 0o600)
        print(f"\nwrote one row per person ({len(by)} people, rule = {a.rule} sample first) to the private file")


if __name__ == "__main__":
    main()
