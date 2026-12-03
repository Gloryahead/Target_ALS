#!/usr/bin/env python3
"""PRIVATE full tables: the COMPLETE clinical_data and wgs_metadata rows (every column, every row, nothing collapsed)
for the people in per_subject.private.tsv (the 208 sequenced subjects).

PARTICIPANT-LEVEL (real subject IDs). Outputs must end in .private.csv; they stay on xdisk (mode 600), are git-ignored
and are never pasted into chat or shared. This script prints only COUNTS to stdout.

Each output row is the original export row, with two columns added at the front: group (ALS / Control) and
haplotype_any_set (all / some / none / mixed across sets) so the haplotype flag sits next to the full data.
The only change to a source value is in *_repeat_size columns: '6/2' is written '6 / 2' so Excel and Sheets do not
turn it into a date.
Usage: python scripts/full_tables_for_people.py per_subject.private.tsv wgs_metadata.csv clinical_data.csv outdir
"""
import argparse
import csv
import os
import sys
from collections import defaultdict


def status(k, n):
    return "all" if k == n else ("none" if k == 0 else "some")


def protect(val, col):
    if col.endswith("_repeat_size") and val:
        return " / ".join(p.strip() for p in val.replace(" / ", "/").split("/"))
    return val


def filter_file(src, dst, grp, hap):
    with open(src, newline="") as fh:
        rd = csv.DictReader(fh)
        fields = rd.fieldnames
        rows = [r for r in rd if r["subject_id"] in grp]
    rows.sort(key=lambda r: (grp[r["subject_id"]], r["subject_id"]))
    with open(dst, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["group", "haplotype_any_set"] + fields)
        for r in rows:
            w.writerow([grp[r["subject_id"]], hap[r["subject_id"]]] + [protect(r[c], c) for c in fields])
    os.chmod(dst, 0o600)
    return len(rows), len({r["subject_id"] for r in rows}), len(fields)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("per_subject")
    ap.add_argument("wgs_metadata")
    ap.add_argument("clinical")
    ap.add_argument("outdir")
    a = ap.parse_args()

    per, grp = defaultdict(set), {}
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            per[r["subject_id"]].add(status(int(r["n_carried"]), int(r["n_targets"])))
            grp[r["subject_id"]] = r["group"]
    hap = {s: (next(iter(v)) if len(v) == 1 else "mixed across sets") for s, v in per.items()}
    os.makedirs(a.outdir, exist_ok=True)

    for src, name in ((a.clinical, "clinical_data_full.private.csv"), (a.wgs_metadata, "wgs_metadata_full.private.csv")):
        dst = os.path.join(a.outdir, name)
        if not dst.endswith(".private.csv"):
            sys.exit("output name must end in .private.csv")
        n_rows, n_people, n_cols = filter_file(src, dst, grp, hap)
        print(f"{name}: {n_rows} rows for {n_people} of {len(grp)} people; {n_cols} source columns (+2 added)")


if __name__ == "__main__":
    main()
