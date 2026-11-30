#!/usr/bin/env python3
"""Cross-tab target-haplotype status (from check_target_variants.py --out-subject --with-ids) against clinical
columns. COUNTS ONLY: cells with fewer than --min-cell people print as '<N'. No subject IDs are printed or written.

Person status = carries ALL / SOME / NONE of the targets in each set they are in (n_carried vs n_targets);
a person whose sets disagree is 'mixed across sets' (same convention as summarise_people.py).

The clinical export has several rows per subject. A subject with more than one distinct non-empty value in a
column is labelled 'varies across rows' (never silently collapsed), and how many such subjects there are is printed.

Usage: python scripts/clinical_by_haplotype.py per_subject.private.tsv clinical_data-export.csv \
           [--group ALS] [--columns als_diagnosis_revised_el_escorial site_of_symptom_onset] [--min-cell 5]
"""
import argparse
import csv
from collections import Counter, defaultdict


def status(k, n):
    return "all" if k == n else ("none" if k == 0 else "some")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("per_subject")
    ap.add_argument("clinical")
    ap.add_argument("--group", default="ALS")
    ap.add_argument("--columns", nargs="*",
                    default=["als_diagnosis_revised_el_escorial", "site_of_symptom_onset"])
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--out-csv", default="",
                    help="also write the tables as one long CSV (column, value, status, n; cells < min-cell as '<N'; no IDs)")
    a = ap.parse_args()
    csv_rows = []

    per = defaultdict(set)
    grp = {}
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            per[r["subject_id"]].add(status(int(r["n_carried"]), int(r["n_targets"])))
            grp[r["subject_id"]] = r["group"]
    people = {s: (next(iter(v)) if len(v) == 1 else "mixed across sets")
              for s, v in per.items() if grp[s] == a.group}

    clin = defaultdict(lambda: defaultdict(set))
    with open(a.clinical, newline="") as fh:
        rd = csv.DictReader(fh)
        missing = [c for c in a.columns + ["subject_id"] if c not in (rd.fieldnames or [])]
        if missing:
            raise SystemExit(f"clinical file lacks columns: {missing}")
        for r in rd:
            for c in a.columns:
                v = (r[c] or "").strip()
                if v:
                    clin[r["subject_id"]][c].add(v)

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    print(f"{a.group} people with a haplotype status: {len(people)}; "
          f"of these in the clinical file: {sum(1 for s in people if s in clin)}")
    statuses = ["all", "some", "none", "mixed across sets"]
    for c in a.columns:
        tab = defaultdict(Counter)
        varies = 0
        for s, st in people.items():
            vals = clin[s][c] if s in clin else set()
            if len(vals) == 0:
                lab = "(no value)"
            elif len(vals) == 1:
                lab = next(iter(vals))
            else:
                lab = "varies across rows"
                varies += 1
            tab[lab][st] += 1
        print(f"\n== {c} x haplotype status ({a.group}); cells < {a.min_cell} suppressed ==")
        print("\t".join(["value"] + statuses))
        for lab in sorted(tab):
            print("\t".join([lab] + [cell(tab[lab][st]) for st in statuses]))
            for st in statuses:
                csv_rows.append([c, lab, st, cell(tab[lab][st])])
        print(f"subjects whose {c} varies across rows: {cell(varies)}")
    if a.out_csv:
        with open(a.out_csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["column", "value", "haplotype_status", "n_people"])
            w.writerows(csv_rows)
        print(f"wrote {a.out_csv} (counts only)")


if __name__ == "__main__":
    main()
