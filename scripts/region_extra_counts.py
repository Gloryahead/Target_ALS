#!/usr/bin/env python3
"""How many ADDITIONAL variants (not among the 16 targets) does each sample carry in the MAPT 3'UTR block, ALS vs Control?

Two outputs:
  --out          group summaries only (no IDs; strata with fewer than --min-cell samples are shown as '<N')
  --out-sample   PRIVATE per-sample file (one row per subject x set, WITH subject IDs): haplotype status of the 16, their
                 zygosity, and every extra variant listed one by one with its genotype (het/hom) and common/rare flag.
                 Keep it on Puma; the name ends in .private.csv so it is gitignored.

Per sample: the distinct non-target variants it carries in the region (default chr17:46025034-46027234, GRCh38), split into
  common = carried by >= --common-min samples of that SET, rare = carried by fewer than that.
Genotype of an extra: het = 0/1, hom = 1/1, other = anything else (e.g. 1/2), so it is never guessed.
Sets are never merged (callers differ). Per-sample VCFs hold only non-reference calls that passed PASS, DP>=10, GQ>=20.
Usage: python scripts/region_extra_counts.py --sheet SHEET --standardised DIR --targets TARGETS --per-subject P
                                             --out OUT.tsv [--out-sample OUT.private.csv]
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


def gt_label(gt):
    al = gt.replace("|", "/").split("/")
    if al == ["1", "1"]:
        return "hom"
    if sorted(al) == ["0", "1"]:
        return "het"
    return "other"


def hap_zygosity(k, n, n_het, n_hom):
    if k == 0:
        return "none"
    if k < n:
        return f"partial ({k} of {n})"
    if n_hom == n:
        return "homozygous"
    if n_het == n:
        return "heterozygous"
    return f"mixed genotypes ({n_het} het, {n_hom} hom)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--standardised", required=True)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--per-subject", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-sample", default=None)
    ap.add_argument("--region", default="chr17:46025034-46027234")
    ap.add_argument("--common-min", type=int, default=5)
    ap.add_argument("--min-cell", type=int, default=5)
    a = ap.parse_args()

    target_keys = {(t["pos"], t["ref"], t["alt"]) for t in ctv.read_targets(a.targets)}
    hap = {}
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k, n = int(r["n_carried"]), int(r["n_targets"])
            hap[(r["subject_id"], r["set"])] = (
                "all 16" if k == n else ("none" if k == 0 else "some"), k, n,
                hap_zygosity(k, n, int(r["n_het"]), int(r["n_hom"])))

    samples = []          # (subject, set, group, hap_status, k, n, hap_zyg, {site: gt_label})
    for r in sheetlib.read_rows(a.sheet):
        s = set_name(r["site"], r["data_type"])
        vcf = os.path.join(a.standardised, s, f"{r['subject']}.small.vcf.gz")
        if not os.path.exists(vcf + ".tbi"):
            continue
        p = subprocess.run(["bcftools", "query", "-r", a.region, "-f", "%POS\t%REF\t%ALT[\t%GT]\n", vcf],
                           capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError("bcftools query failed (VCF unreadable or not indexed)")
        sites = {}
        for line in p.stdout.splitlines():
            f = line.split("\t")
            if len(f) > 3 and ctv.alt_count(f[3]) >= 1 and (f[0], f[1], f[2]) not in target_keys:
                sites[(f[0], f[1], f[2])] = gt_label(f[3])
        h = hap.get((r["subject"], s), ("none", 0, len(target_keys), "none"))
        samples.append((r["subject"], s, r["group"], h[0], h[1], h[2], h[3], sites))

    carriers = defaultdict(Counter)           # set -> site -> number of samples carrying it
    for _, s, _, _, _, _, _, sites in samples:
        carriers[s].update(sites.keys())

    # per (set, group, hap): list of (common, rare, het, hom)
    rows = defaultdict(list)
    sample_rows = []
    for subj, s, g, h, k, n, hz, sites in samples:
        nc = sum(1 for x in sites if carriers[s][x] >= a.common_min)
        nr = len(sites) - nc
        nhet = sum(1 for v in sites.values() if v == "het")
        nhom = sum(1 for v in sites.values() if v == "hom")
        rows[(s, g, h)].append((nc, nr, nhet, nhom))
        rows[(s, g, "any")].append((nc, nr, nhet, nhom))
        listing = "; ".join(
            f"{x[0]} {x[1]}>{x[2]} ({sites[x]}, {'common' if carriers[s][x] >= a.common_min else 'rare'})"
            for x in sorted(sites, key=lambda y: int(y[0])))
        sample_rows.append([subj, g, s, f"{k} of {n}", h, hz, len(sites), nc, nr, nhet, nhom,
                            len(sites) - nhet - nhom, listing])

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    hdr = ["set", "group", "haplotype", "n_samples", "mean_extra", "median_extra", "max_extra",
           "mean_common_extra", "mean_rare_extra", "mean_het_extra", "mean_hom_extra", "samples_with_any_rare"]
    out = ["\t".join(hdr)]
    for key in sorted(rows, key=lambda k: (k[0], k[1], ["any", "all 16", "none", "some"].index(k[2]))):
        v = rows[key]
        if len(v) < a.min_cell:
            out.append("\t".join([key[0], key[1], key[2], cell(len(v))] + ["NA"] * 8))
            continue
        tot = [c + r for c, r, _, _ in v]
        out.append("\t".join([key[0], key[1], key[2], str(len(v)), f"{statistics.mean(tot):.2f}",
                              f"{statistics.median(tot):g}", str(max(tot)),
                              f"{statistics.mean(x[0] for x in v):.2f}", f"{statistics.mean(x[1] for x in v):.2f}",
                              f"{statistics.mean(x[2] for x in v):.2f}", f"{statistics.mean(x[3] for x in v):.2f}",
                              str(sum(1 for x in v if x[1] > 0))]))
    with open(a.out, "w") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"region {a.region}; samples: {len(samples)}; common = carried by >= {a.common_min} samples of the set\n")
    print("\n".join(out))
    print(f"\nwrote {a.out} (group summaries only; no IDs)")

    if a.out_sample:
        with open(a.out_sample, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["subject_id", "group", "set", "n_of_16_carried", "haplotype_status", "haplotype_zygosity",
                        "n_extra_variants", "n_extra_common", "n_extra_rare", "n_extra_het", "n_extra_hom",
                        "n_extra_other_gt", "extra_variants_detail"])
            w.writerows(sorted(sample_rows, key=lambda r: (r[2], r[1], r[0])))
        print(f"wrote {a.out_sample} (PRIVATE: has subject IDs; do not share or paste)")


if __name__ == "__main__":
    main()
