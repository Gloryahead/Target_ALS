#!/usr/bin/env python3
"""Clinical visits: which fields change between visits, and (optionally) a one-row-per-person file with a STATED rule.

COUNTS ONLY on stdout (cells < --min-cell as '<N'). The optional per-person CSV has real subject IDs: it must end in
.private.csv, stays on xdisk (mode 600), is git-ignored and is never pasted into chat.

Reads the full clinical file written by full_tables_for_people.py (clinical_data_full.private.csv: every visit row for
the sequenced people, with group and haplotype_any_set in front). The visit order is visit_number (numeric).
Prints:
  1) per column: number of people whose value differs between their visits (fixed fields should be ~0)
  2) ALS: revised El Escorial category at the first visit vs the last visit (people with >= 2 visits)
  3) visits per person by group
Optional: --out-one-row F.private.csv --rule latest|first   -> the row of the latest (highest visit_number) or first visit.
Usage: python scripts/clinical_visits.py clinical_data_full.private.csv [--out-one-row out.private.csv --rule latest]
"""
import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

ESC = "als_diagnosis_revised_el_escorial"


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("inf")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("clinical_full")
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--out-one-row", default="")
    ap.add_argument("--rule", choices=["latest", "first"], default="latest")
    a = ap.parse_args()

    with open(a.clinical_full, newline="") as fh:
        rd = csv.DictReader(fh)
        fields = rd.fieldnames
        rows = list(rd)
    for need in ("subject_id", "visit_number", "group"):
        if need not in fields:
            sys.exit(f"missing column {need}")
    by = defaultdict(list)
    for r in rows:
        by[r["subject_id"]].append(r)
    for s in by:
        by[s].sort(key=lambda r: num(r["visit_number"]))

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    multi = {s: v for s, v in by.items() if len(v) > 1}
    print(f"rows: {len(rows)}; people: {len(by)}; people with >= 2 visits: {len(multi)}")

    print("\n== 3) visits per person, by group ==")
    for g in sorted({r['group'] for r in rows}):
        c = Counter(len(v) for v in by.values() if v[0]["group"] == g)
        print(g, "visits->people:", ", ".join(f"{k}:{cell(n)}" for k, n in sorted(c.items())))

    print("\n== 1) people whose value changes between visits (of the people with >= 2 visits) ==")
    skip = {"group", "haplotype_any_set", "subject_id", "visit_number", "ingestion_date"}
    for c in fields:
        if c in skip:
            continue
        n = sum(1 for v in multi.values() if len({(r[c] or "").strip() for r in v}) > 1)
        if n:
            print(f"  {c}\t{cell(n)}")
    print("  (columns not listed never change between visits)")

    if ESC in fields:
        print(f"\n== 2) ALS: {ESC}, first visit -> last visit (people with >= 2 visits; cells < {a.min_cell} suppressed) ==")
        tr = Counter()
        for s, v in multi.items():
            if v[0]["group"] == "ALS":
                tr[((v[0][ESC] or "(no value)"), (v[-1][ESC] or "(no value)"))] += 1
        for (f0, f1), n in sorted(tr.items()):
            print(f"  {f0} -> {f1}\t{cell(n)}")

    if a.out_one_row:
        if not a.out_one_row.endswith(".private.csv"):
            sys.exit("output name must end in .private.csv")
        pick = (lambda v: v[-1]) if a.rule == "latest" else (lambda v: v[0])
        with open(a.out_one_row, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(fields + ["n_visits", "row_rule"])
            for s in sorted(by, key=lambda x: (by[x][0]["group"], x)):
                r = pick(by[s])
                w.writerow([r[c] for c in fields] + [len(by[s]), a.rule])
        os.chmod(a.out_one_row, 0o600)
        print(f"\nwrote one row per person ({len(by)} people, rule = {a.rule} visit) to the private file")


if __name__ == "__main__":
    main()
