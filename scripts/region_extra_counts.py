#!/usr/bin/env python3
"""How many ADDITIONAL variants (not among the 16 targets) does each sample carry in the MAPT 3'UTR block, ALS vs Control?
COUNTS ONLY (group summaries; strata with fewer than --min-cell samples are shown as '<N'). No subject IDs.

Per sample (subject x set): the number of distinct non-target variants it carries in the region
(default chr17:46025034-46027234, GRCh38), split into
  common_extra = sites carried by >= --common-min samples of that SET (the same recurring sites in many people)
  rare_extra   = sites carried by fewer than --common-min samples of that set (private or near-private)
and summarised per set x group x haplotype status (carries ALL / NONE / SOME of the 16 targets): n samples, mean and
median extra variants per sample, max, and how many samples carry at least one rare extra variant.
Sets are never merged (callers differ). Per-sample VCFs hold only non-reference calls that passed PASS, DP>=10, GQ>=20.
Usage: python scripts/region_extra_counts.py --sheet SHEET --standardised DIR --targets TARGETS --per-subject P --out OUT.tsv
"""
import argparse
import csv
import os
import statistics
import subprocess
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "workflow", "scripts"))
import sheetlib  # noqa: E402
import check_target_variants as ctv  # noqa: E402


def set_name(site, data_type):
    return f"{site}_{data_type}".lower()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--standardised", required=True)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--per-subject", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--region", default="chr17:46025034-46027234")
    ap.add_argument("--common-min", type=int, default=5)
    ap.add_argument("--min-cell", type=int, default=5)
    a = ap.parse_args()

    target_keys = {(t["pos"], t["ref"], t["alt"]) for t in ctv.read_targets(a.targets)}
    hap = {}
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k, n = int(r["n_carried"]), int(r["n_targets"])
            hap[(r["subject_id"], r["set"])] = "all 16" if k == n else ("none" if k == 0 else "some")

    samples = []          # (set, group, hap_status, set_of_non_target_sites)
    for r in sheetlib.read_rows(a.sheet):
        s = set_name(r["site"], r["data_type"])
        vcf = os.path.join(a.standardised, s, f"{r['subject']}.small.vcf.gz")
        if not os.path.exists(vcf + ".tbi"):
            continue
        p = subprocess.run(["bcftools", "query", "-r", a.region, "-f", "%POS\t%REF\t%ALT[\t%GT]\n", vcf],
                           capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError("bcftools query failed (VCF unreadable or not indexed)")
        sites = set()
        for line in p.stdout.splitlines():
            f = line.split("\t")
            if len(f) > 3 and ctv.alt_count(f[3]) >= 1 and (f[0], f[1], f[2]) not in target_keys:
                sites.add((f[0], f[1], f[2]))
        samples.append((s, r["group"], hap.get((r["subject"], s), "none"), sites))

    carriers = defaultdict(Counter)           # set -> site -> number of samples carrying it
    for s, _, _, sites in samples:
        carriers[s].update(sites)

    rows = defaultdict(list)                  # (set, group, hap) -> [(n_common, n_rare)]
    for s, g, h, sites in samples:
        common = sum(1 for x in sites if carriers[s][x] >= a.common_min)
        rows[(s, g, h)].append((common, len(sites) - common))
        rows[(s, g, "any")].append((common, len(sites) - common))

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    hdr = ["set", "group", "haplotype", "n_samples", "mean_extra", "median_extra", "max_extra",
           "mean_common_extra", "mean_rare_extra", "samples_with_any_rare"]
    out = ["\t".join(hdr)]
    for key in sorted(rows, key=lambda k: (k[0], k[1], ["any", "all 16", "none", "some"].index(k[2]))):
        v = rows[key]
        if len(v) < a.min_cell:
            out.append("\t".join([key[0], key[1], key[2], cell(len(v))] + ["NA"] * 6))
            continue
        tot = [c + r for c, r in v]
        out.append("\t".join([key[0], key[1], key[2], str(len(v)), f"{statistics.mean(tot):.2f}",
                              f"{statistics.median(tot):g}", str(max(tot)),
                              f"{statistics.mean(c for c, _ in v):.2f}", f"{statistics.mean(r for _, r in v):.2f}",
                              str(sum(1 for _, r in v if r > 0))]))
    with open(a.out, "w") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"region {a.region}; samples: {len(samples)}; common = carried by >= {a.common_min} samples of the set\n")
    print("\n".join(out))
    print(f"\nwrote {a.out} (group summaries only; no IDs)")


if __name__ == "__main__":
    main()
