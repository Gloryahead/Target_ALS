#!/usr/bin/env python3
"""Top N most-mutated genes FOR EACH SAMPLE (one sample = one subject x set), from the snpEff-annotated VCFs.

PARTICIPANT-LEVEL (real subject IDs, real variant burden per person). Outputs must end in .private.csv; they stay on
xdisk (mode 600), are git-ignored and are never pasted into chat or shared. Stdout prints only COUNTS.

Per sample: every variant whose snpEff ANN has impact in --impacts (default HIGH,MODERATE = protein-altering) is
counted once per gene (a variant hitting two genes counts for both). Genes are ranked by number of such variants
(ties: more HIGH first, then gene name) and the top --top are written.
CAVEAT: no population-frequency filter (gnomAD is not configured), so common variants count. Long, polymorphic genes
(mucins, titin, ...) rank high in nearly every sample; read it as "genes carrying many protein-altering variants".

Outputs:  <prefix>_long.private.csv   subject_id, group, set, rank, gene, n_variants, n_high
          <prefix>_wide.private.csv   one row per sample: top1_gene, top1_n, ... topN_gene, topN_n
Usage: python scripts/top_genes_per_sample.py --sheet SHEET --annotated <outdir>/annotated --prefix OUT/top10_genes_per_sample
"""
import argparse
import csv
import os
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "workflow", "scripts"))
import sheetlib  # noqa: E402


def set_name(site, data_type):
    return f"{site}_{data_type}".lower()


def genes_for(vcf, impacts):
    """-> (Counter gene -> n variants, Counter gene -> n HIGH variants); streams bcftools output."""
    expr = " || ".join(f'INFO/ANN~"{i}"' for i in impacts)
    p = subprocess.Popen(["bcftools", "view", "-H", "-i", expr, vcf], stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    n_all, n_high = Counter(), Counter()
    for line in p.stdout:
        info = line.split("\t", 8)[7]
        ann = next((x[4:] for x in info.split(";") if x.startswith("ANN=")), "")
        seen = {}
        for entry in ann.split(","):
            f = entry.split("|")
            if len(f) > 3 and f[2] in impacts and f[3]:
                seen[f[3]] = seen.get(f[3], False) or f[2] == "HIGH"
        for g, high in seen.items():
            n_all[g] += 1
            n_high[g] += int(high)
    if p.wait() != 0:
        raise RuntimeError("bcftools failed (VCF unreadable or not indexed)")
    return n_all, n_high


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--annotated", required=True)
    ap.add_argument("--prefix", required=True, help="output prefix, e.g. <dir>/top10_genes_per_sample")
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--impacts", default="HIGH,MODERATE")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    impacts = set(a.impacts.split(","))

    jobs = []
    for r in sheetlib.read_rows(a.sheet):
        s = set_name(r["site"], r["data_type"])
        v = os.path.join(a.annotated, s, f"{r['subject']}.ann.vcf.gz")
        if os.path.exists(v):
            jobs.append((r["subject"], r["group"], s, v))
    print(f"annotated VCFs found: {len(jobs)}")
    with ThreadPoolExecutor(max_workers=a.threads) as ex:
        res = list(ex.map(lambda j: genes_for(j[3], impacts), jobs))

    long_p, wide_p = a.prefix + "_long.private.csv", a.prefix + "_wide.private.csv"
    with open(long_p, "w", newline="") as fl, open(wide_p, "w", newline="") as fw:
        wl, ww = csv.writer(fl), csv.writer(fw)
        wl.writerow(["subject_id", "group", "set", "rank", "gene", "n_variants", "n_high"])
        ww.writerow(["subject_id", "group", "set"] + [f"top{i}_{k}" for i in range(1, a.top + 1) for k in ("gene", "n")])
        for (subj, grp, s, _), (n_all, n_high) in sorted(zip(jobs, res), key=lambda x: (x[0][2], x[0][1], x[0][0])):
            ranked = sorted(n_all, key=lambda g: (-n_all[g], -n_high[g], g))[:a.top]
            for i, g in enumerate(ranked, 1):
                wl.writerow([subj, grp, s, i, g, n_all[g], n_high[g]])
            wide = [x for g in ranked for x in (g, n_all[g])] + [""] * 2 * (a.top - len(ranked))
            ww.writerow([subj, grp, s] + wide)
    for pth in (long_p, wide_p):
        os.chmod(pth, 0o600)
    print(f"wrote {len(jobs)} samples to the private files (top {a.top} genes each; impacts {a.impacts})")


if __name__ == "__main__":
    main()
