#!/usr/bin/env python3
"""Cross-tab target-haplotype status against WGS metadata (variant status, repeat expansions, genetic ancestry, sex).
COUNTS ONLY: cells with fewer than --min-cell people print as '<N'. No subject IDs are printed or written.

Haplotype status per person (from check_target_variants.py --out-subject --with-ids): carries ALL / SOME / NONE of the
targets in each set they are in; a person whose sets disagree is 'mixed across sets'.

wgs_metadata has one row per sample, so a subject can have several rows. For every column a subject with more than one
distinct non-empty value is labelled 'varies across rows' (never silently collapsed) and counted.
Dominant ancestry = the genetic-ancestry proportion >= --anc-min (default 0.8); otherwise 'admixed (no proportion >= 0.8)'.

Usage: python scripts/metadata_by_haplotype.py per_subject.private.tsv wgs_metadata-export.csv [--out-csv counts.csv]
"""
import argparse
import csv
from collections import Counter, defaultdict

ANC = {"african": "prop_african_genetic_ancestry", "european": "prop_european_genetic_ancestry",
       "south_asian": "prop_south_asian_genetic_ancestry", "east_asian": "prop_east_asian_genetic_ancestry",
       "native_american": "prop_native_american_genetic_ancestry"}
COLS = ["ancestry_dominant", "als_associated_genomic_variants_status", "c9orf72_pathogenic_repeat_expansion",
        "atxn2_pathogenic_repeat_expansion", "sex_from_genotype"]
STATUSES = ["all", "some", "none", "mixed across sets"]


def status(k, n):
    return "all" if k == n else ("none" if k == 0 else "some")


def dominant(row, thr):
    best, name = -1.0, ""
    for nm, col in ANC.items():
        try:
            v = float(row[col])
        except (ValueError, TypeError):
            continue
        if v > best:
            best, name = v, nm
    if best < 0:
        return ""
    return name if best >= thr else "admixed (no proportion >= %.1f)" % thr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("per_subject")
    ap.add_argument("metadata")
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--anc-min", type=float, default=0.8)
    ap.add_argument("--out-csv", default="")
    a = ap.parse_args()

    per, grp = defaultdict(set), {}
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            per[r["subject_id"]].add(status(int(r["n_carried"]), int(r["n_targets"])))
            grp[r["subject_id"]] = r["group"]
    people = {s: (next(iter(v)) if len(v) == 1 else "mixed across sets") for s, v in per.items()}

    meta = defaultdict(lambda: defaultdict(set))
    with open(a.metadata, newline="") as fh:
        rd = csv.DictReader(fh)
        need = ["subject_id"] + list(ANC.values()) + COLS[1:]
        missing = [c for c in need if c not in (rd.fieldnames or [])]
        if missing:
            raise SystemExit(f"metadata file lacks columns: {missing}")
        for r in rd:
            d = dominant(r, a.anc_min)
            if d:
                meta[r["subject_id"]]["ancestry_dominant"].add(d)
            for c in COLS[1:]:
                v = (r[c] or "").strip()
                if v:
                    meta[r["subject_id"]][c].add(v)

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    out_rows = []
    for g in ("ALS", "Control"):
        ppl = {s: st for s, st in people.items() if grp[s] == g}
        print(f"\n######## {g}: {len(ppl)} people; in wgs_metadata: {sum(1 for s in ppl if s in meta)}")
        for c in COLS:
            tab, varies = defaultdict(Counter), 0
            for s, st in ppl.items():
                vals = meta[s][c] if s in meta else set()
                if not vals:
                    lab = "(no value)"
                elif len(vals) == 1:
                    lab = next(iter(vals))
                else:
                    lab, varies = "varies across rows", varies + 1
                tab[lab][st] += 1
            print(f"\n== {g}: {c} x haplotype status; cells < {a.min_cell} suppressed ==")
            print("\t".join(["value"] + STATUSES))
            for lab in sorted(tab):
                print("\t".join([lab] + [cell(tab[lab][st]) for st in STATUSES]))
                for st in STATUSES:
                    out_rows.append([g, c, lab, st, cell(tab[lab][st])])
            print(f"subjects whose {c} varies across rows: {cell(varies)}")
    if a.out_csv:
        with open(a.out_csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["group", "column", "value", "haplotype_status", "n_people"])
            w.writerows(out_rows)
        print(f"\nwrote {a.out_csv} (counts only)")


if __name__ == "__main__":
    main()
