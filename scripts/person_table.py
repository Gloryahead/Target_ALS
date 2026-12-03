#!/usr/bin/env python3
"""PRIVATE per-person table: MAPT haplotype status next to clinical and WGS-metadata columns, one row per person.

PARTICIPANT-LEVEL (real subject IDs). The output must be named *.private.csv, stays on xdisk, is git-ignored and is
never pasted into chat or shared. This script prints only COUNTS to stdout.

Columns: subject_id, group, haplotype_any_set (all / some / none / mixed across sets), n_targets_carried_<set> and
n_targets (per set; empty if the person is not in that set), the El Escorial / onset / diagnosis columns, reported_*
mutations, the WGS-metadata variant status and repeat expansions, dominant genetic ancestry and sex.
A person with several rows and more than one distinct value in a column gets those values joined with ' || '
(nothing is silently collapsed). A single ' | ' inside a value is the source's own separator between findings in
one cell. n_clinical_rows / n_wgs_metadata_rows give each person's number of source rows.
Usage: python scripts/person_table.py per_subject.private.tsv wgs_metadata.csv clinical_data.csv out.private.csv
"""
import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

# Separator between DIFFERENT metadata rows of one person. The source text itself uses ' | ' between findings inside
# one cell (e.g. 'None | CNV - PEN | None'), so a different separator keeps the two cases apart.
ROWSEP = " || "

ANC = {"african": "prop_african_genetic_ancestry", "european": "prop_european_genetic_ancestry",
       "south_asian": "prop_south_asian_genetic_ancestry", "east_asian": "prop_east_asian_genetic_ancestry",
       "native_american": "prop_native_american_genetic_ancestry"}
CLIN_BASE = ["als_diagnosis_revised_el_escorial", "site_of_symptom_onset", "year_of_symptom_onset",
             "year_of_als_diagnosis", "race", "ethnicity"]
WGS_COLS = ["sex_from_genotype", "als_associated_genomic_variants_status", "als_associated_genomic_variants_pathogenic",
            "als_associated_genomic_variants_vus", "c9orf72_pathogenic_repeat_expansion", "c9orf72_repeat_size",
            "atxn2_pathogenic_repeat_expansion", "atxn2_repeat_size"]
SETS = ["nygc_sr", "psomagen_sr", "psomagen_lr"]


def protect(val, col):
    """Repeat sizes are 'allele1/allele2' (e.g. 6/2). Excel and Sheets turn those into dates (6-Feb). '6 / 2' with
    spaces stays text, so write them that way; the digits are unchanged."""
    if col.endswith("_repeat_size"):
        return " / ".join(p.strip() for p in val.replace(" / ", "/").split("/"))
    return val


def status(k, n):
    return "all" if k == n else ("none" if k == 0 else "some")


def zygosity(k, n, n_het, n_hom):
    """Zygosity of the target haplotype in ONE set, from the called genotypes of the n targets (not phased).
    homozygous = all n targets are 1/1; heterozygous = all n are 0/1; partial = some but not all targets carried;
    'mixed' = all carried but a mix of het and hom calls (e.g. a caller differing on an indel)."""
    if k == 0:
        return "none"
    if k < n:
        return "partial"
    if n_hom == n:
        return "homozygous"
    if n_het == n:
        return "heterozygous"
    return f"mixed genotypes ({n_het} het, {n_hom} hom)"


def collect(path, cols):
    d = defaultdict(lambda: defaultdict(list))
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh)
        for r in rd:
            for c in cols:
                if c in r:
                    v = (r[c] or "").strip()
                    if v and v not in d[r["subject_id"]][c]:
                        d[r["subject_id"]][c].append(v)
    return d, rd.fieldnames


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("per_subject")
    ap.add_argument("wgs_metadata")
    ap.add_argument("clinical")
    ap.add_argument("out")
    a = ap.parse_args()
    if not a.out.endswith(".private.csv"):
        sys.exit("output name must end in .private.csv (git-ignored)")

    per = defaultdict(dict)       # subject -> set -> (k, n)
    zy = defaultdict(dict)        # subject -> set -> zygosity label of the haplotype in that set
    grp = {}
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            per[r["subject_id"]][r["set"]] = (int(r["n_carried"]), int(r["n_targets"]))
            zy[r["subject_id"]][r["set"]] = zygosity(int(r["n_carried"]), int(r["n_targets"]),
                                                     int(r["n_het"]), int(r["n_hom"]))
            grp[r["subject_id"]] = r["group"]

    with open(a.clinical, newline="") as fh:
        head = next(csv.reader(fh))
    rep_cols = [c for c in head if c.startswith("reported_") and c.endswith("_mutation")]
    clin_cols = [c for c in CLIN_BASE + rep_cols + ["other_reported_als_associated_genomic_variants"] if c in head]
    clin, _ = collect(a.clinical, clin_cols)
    wgs, _ = collect(a.wgs_metadata, WGS_COLS)

    anc = defaultdict(set)
    with open(a.wgs_metadata, newline="") as fh:
        for r in csv.DictReader(fh):
            best, name = -1.0, ""
            for nm, col in ANC.items():
                try:
                    v = float(r[col])
                except (ValueError, TypeError, KeyError):
                    continue
                if v > best:
                    best, name = v, nm
            if best >= 0:
                anc[r["subject_id"]].add(name if best >= 0.8 else "admixed")

    def n_rows_by_subject(path):
        with open(path, newline="") as fh:
            return Counter(r["subject_id"] for r in csv.DictReader(fh))
    n_wgs, n_clin = n_rows_by_subject(a.wgs_metadata), n_rows_by_subject(a.clinical)

    cols = (["subject_id", "group", "haplotype_any_set", "haplotype_hom_or_het", "haplotype_zygosity"] +
            [f"n_carried_{s}" for s in SETS] + ["n_targets"] + [f"zygosity_{s}" for s in SETS] +
            ["n_clinical_rows", "n_wgs_metadata_rows"] + clin_cols + list(WGS_COLS) + ["ancestry_dominant"])
    zyg_counts, simple_counts = Counter(), Counter()
    n_rows = 0
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for s in sorted(per, key=lambda x: (grp[x], x)):
            sts = {status(k, n) for k, n in per[s].values()}
            hap = next(iter(sts)) if len(sts) == 1 else "mixed across sets"
            zs = {v for v in zy[s].values()}
            zov = next(iter(zs)) if len(zs) == 1 else "differs across sets: " + " / ".join(sorted(zs))
            zyg_counts[(grp[s], zov.split(" (")[0])] += 1
            # plain label: homozygous / heterozygous only when ALL 16 calls agree (in every set the person is in)
            simple = {"homozygous": "homozygous", "heterozygous": "heterozygous",
                      "none": "not a carrier"}.get(zov, "unclear (see haplotype_zygosity)")
            simple_counts[(grp[s], simple)] += 1
            row = [s, grp[s], hap, simple, zov] + [per[s][x][0] if x in per[s] else "" for x in SETS]
            row.append(next(iter(per[s].values()))[1])
            row += [zy[s].get(x, "") for x in SETS]
            row += [n_clin.get(s, 0), n_wgs.get(s, 0)]
            row += [ROWSEP.join(clin[s][c]) if s in clin else "" for c in clin_cols]
            row += [protect(ROWSEP.join(wgs[s][c]), c) if s in wgs else "" for c in WGS_COLS]
            row.append(ROWSEP.join(sorted(anc[s])) if s in anc else "")
            w.writerow(row)
            n_rows += 1
    os.chmod(a.out, 0o600)
    print("haplotype_hom_or_het per person, counts only (cells < 5 shown as '<5'):")
    for key in sorted(simple_counts):
        n = simple_counts[key]
        print(f"  {key[0]}\t{key[1]}\t{'<5' if 0 < n < 5 else n}")
    print("haplotype zygosity (detailed) per person, counts only (cells < 5 shown as '<5'):")
    for key in sorted(zyg_counts):
        n = zyg_counts[key]
        print(f"  {key[0]}\t{key[1]}\t{'<5' if 0 < n < 5 else n}")
    print(f"wrote {n_rows} people ({sum(1 for s in per if grp[s]=='ALS')} ALS, "
          f"{sum(1 for s in per if grp[s]=='Control')} Control) to the private file; "
          f"in clinical: {sum(1 for s in per if s in clin)}; in wgs_metadata: {sum(1 for s in per if s in wgs)}")


if __name__ == "__main__":
    main()
