#!/usr/bin/env python3
"""Most frequently mutated genes, per set x group (never pooled across sets). COUNTS ONLY.

For every subject in the sample sheet, reads the uniformly snpEff-annotated small-variant VCF
(<outdir>/annotated/<set>/<subject>.ann.vcf.gz), keeps variants whose ANN has impact HIGH or MODERATE
(protein-altering), and counts each gene once per subject. Output (CSV, no subject IDs):
    set, group, site, gene, n_subjects (in group), n_carriers, frac_carriers, n_variants
n_carriers / n_variants below --min-cell (but > 0) are written as '<N' and frac_carriers is left empty.

CAVEAT: there is no population-frequency filter here (gnomAD is not configured), so common variants are
included. Long, polymorphic genes (e.g. mucins, titin) dominate such lists in every cohort; read this as
"genes with protein-altering variants", not "disease genes". Compare within a set only.
Usage: python scripts/gene_burden.py --sheet SHEET --annotated <outdir>/annotated --out gene_counts.csv [--threads 8]
"""
import argparse
import csv
import os
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "workflow", "scripts"))
import sheetlib  # noqa: E402

KEEP = {"HIGH", "MODERATE"}


def set_name(site, data_type):
    return f"{site}_{data_type}".lower()


def genes_for(vcf):
    """-> (Counter gene -> n variants, set of genes) for one subject; raises on a bcftools failure."""
    # stream line by line (never hold the whole output in memory: short-read VCFs have millions of records)
    p = subprocess.Popen(
        ["bcftools", "view", "-H", "-i", 'INFO/ANN~"HIGH" || INFO/ANN~"MODERATE"', vcf],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    nvar = Counter()
    for line in p.stdout:
        info = line.split("\t", 8)[7]
        ann = next((x[4:] for x in info.split(";") if x.startswith("ANN=")), "")
        seen = set()
        for entry in ann.split(","):
            f = entry.split("|")
            if len(f) > 3 and f[2] in KEEP and f[3]:
                seen.add(f[3])
        for g in seen:
            nvar[g] += 1
    if p.wait() != 0:
        raise RuntimeError("bcftools failed (VCF unreadable or not indexed)")
    return nvar


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--annotated", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--top", type=int, default=20, help="genes per set in the 'most frequently mutated' table")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    rows = sheetlib.read_rows(a.sheet)
    jobs = []
    for r in rows:
        s = set_name(r["site"], r["data_type"])
        jobs.append((s, r["group"], r["site"], os.path.join(a.annotated, s, f"{r['subject']}.ann.vcf.gz")))
    ok = [j for j in jobs if os.path.exists(j[3])]
    print(f"sample-sheet rows: {len(jobs)}; annotated VCFs found: {len(ok)}")

    with ThreadPoolExecutor(max_workers=a.threads) as ex:
        results = list(ex.map(lambda j: genes_for(j[3]), ok))

    n_subj = Counter((s, g, site) for s, g, site, _ in ok)
    carriers = defaultdict(Counter)
    variants = defaultdict(Counter)
    for (s, g, site, _), nvar in zip(ok, results):
        for gene, n in nvar.items():
            carriers[(s, g, site)][gene] += 1
            variants[(s, g, site)][gene] += n

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["set", "group", "site", "gene", "n_subjects", "n_carriers", "frac_carriers", "n_variants"])
        for key in sorted(n_subj):
            for gene, c in carriers[key].most_common():
                frac = "" if c < a.min_cell else f"{c / n_subj[key]:.4f}"
                w.writerow(list(key) + [gene, n_subj[key], cell(c), frac, cell(variants[key][gene])])
    print(f"wrote {a.out} (counts only; cells < {a.min_cell} suppressed)")
    for key in sorted(n_subj):
        top = ", ".join(f"{g}:{c}" for g, c in carriers[key].most_common(5))
        print(f"{key[0]} {key[1]} n={n_subj[key]}  top5 genes (subjects): {top}")

    # "Most frequently mutated genes" table, one per SET (never pooled across sets; ALS + Control together within a set):
    # genes ranked by the number of mutated samples, with the ALS / Control split.
    top_path = os.path.splitext(a.out)[0] + "_top_per_set.tsv"
    with open(top_path, "w") as fh:
        fh.write("set\trank\tgene\tn_mutated_samples\tn_ALS\tn_Control\tn_samples_in_set\tfrac_of_set\n")
        for s in sorted({k[0] for k in n_subj}):
            keys = [k for k in n_subj if k[0] == s]
            tot = Counter()
            for k in keys:
                tot.update(carriers[k])
            n_set = sum(n_subj[k] for k in keys)
            print(f"\n== {s}: top {a.top} genes by number of mutated samples (n samples = {n_set}; HIGH/MODERATE) ==")
            print("rank\tgene\tmutated_samples\tALS\tControl\tfraction")
            for i, (gene, n) in enumerate(tot.most_common(a.top), 1):
                als = sum(carriers[k][gene] for k in keys if k[1] == "ALS")
                ctl = sum(carriers[k][gene] for k in keys if k[1] == "Control")
                frac = f"{n / n_set:.3f}"
                fh.write("\t".join(str(x) for x in [s, i, gene, n, cell(als), cell(ctl), n_set, frac]) + "\n")
                print(f"{i}\t{gene}\t{n}\t{cell(als)}\t{cell(ctl)}\t{frac}")
    print(f"\nwrote {top_path}")


if __name__ == "__main__":
    main()
