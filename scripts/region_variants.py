#!/usr/bin/env python3
"""Every variant in a region (default: the MAPT 3'UTR block chr17:46025034-46027234, GRCh38) across all samples, and how
each one relates to the 16 target variants / the target haplotype. COUNTS ONLY (cells < --min-cell as '<N').

For each sample (subject x set) the standardised small-variant VCF is queried over the region; every distinct
(pos, ref, alt) is tallied per set x group: carriers, het, hom, and how many of its carriers carry ALL / SOME / NONE of the
targets (the person's haplotype status in that set, from per_subject.private.tsv). A non-target variant whose carriers are
nearly all haplotype carriers is a candidate extra haplotype member; one spread over non-carriers is independent variation.
Sites are never merged across sets (callers differ). Per-sample VCFs hold only non-reference calls that passed the
pipeline filters (PASS, DP>=10, GQ>=20), so this finds carriers, not hom-ref, and can miss low-coverage sites.

Output TSV: set group pos ref alt target_label n_samples n_carriers n_het n_hom carriers_hap_all carriers_hap_some
carriers_hap_none. No subject IDs. Usage:
  python scripts/region_variants.py --sheet SHEET --standardised <outdir>/standardised --targets TARGETS \
      --per-subject per_subject.private.tsv --out region_variants.tsv [--region chr17:46025034-46027234]
"""
import argparse
import os
import subprocess
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "workflow", "scripts"))
import sheetlib  # noqa: E402
import check_target_variants as ctv  # noqa: E402  (same folder: read_targets, alt_count)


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
    ap.add_argument("--min-cell", type=int, default=5)
    a = ap.parse_args()

    targets = {(t["pos"], t["ref"], t["alt"]): t["label"] for t in ctv.read_targets(a.targets)}

    hap = {}
    import csv
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k, n = int(r["n_carried"]), int(r["n_targets"])
            hap[(r["subject_id"], r["set"])] = "all" if k == n else ("none" if k == 0 else "some")

    n_samples = Counter()
    tally = defaultdict(lambda: Counter())   # (set, group, pos, ref, alt) -> Counter(carriers, het, hom, all, some, none)
    missing = 0
    for r in sheetlib.read_rows(a.sheet):
        s = set_name(r["site"], r["data_type"])
        vcf = os.path.join(a.standardised, s, f"{r['subject']}.small.vcf.gz")
        if not os.path.exists(vcf + ".tbi"):
            missing += 1
            continue
        n_samples[(s, r["group"])] += 1
        p = subprocess.run(["bcftools", "query", "-r", a.region, "-f", "%POS\t%REF\t%ALT[\t%GT]\n", vcf],
                           capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError("bcftools query failed (VCF unreadable or not indexed)")
        h = hap.get((r["subject"], s), "none")
        for line in p.stdout.splitlines():
            f = line.split("\t")
            n = ctv.alt_count(f[3]) if len(f) > 3 else 0
            if n < 1:
                continue
            c = tally[(s, r["group"], f[0], f[1], f[2])]
            c["carriers"] += 1
            c["hom" if n >= 2 else "het"] += 1
            c[h] += 1

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    keys = sorted(tally, key=lambda k: (k[0], k[1], int(k[2]), k[3], k[4]))
    with open(a.out, "w") as fh:
        fh.write("set\tgroup\tpos\tref\talt\ttarget_label\tn_samples\tn_carriers\tn_het\tn_hom\t"
                 "carriers_hap_all\tcarriers_hap_some\tcarriers_hap_none\n")
        for k in keys:
            c = tally[k]
            fh.write("\t".join([k[0], k[1], k[2], k[3], k[4], targets.get((k[2], k[3], k[4]), ""),
                                str(n_samples[(k[0], k[1])]), cell(c["carriers"]), cell(c["het"]), cell(c["hom"]),
                                cell(c["all"]), cell(c["some"]), cell(c["none"])]) + "\n")
    print(f"region {a.region}; samples with a VCF: {sum(n_samples.values())}; skipped (no VCF/index): {missing}")
    print(f"wrote {a.out} (counts only; cells < {a.min_cell} suppressed)")

    # summary per set (ALS + Control together inside a set; sets never merged)
    for s in sorted({k[0] for k in tally}):
        agg = defaultdict(Counter)
        for k in tally:
            if k[0] == s:
                agg[(k[2], k[3], k[4])].update(tally[k])
        tgt = [x for x in agg if x in targets]
        oth = [x for x in agg if x not in targets]
        big = [x for x in oth if agg[x]["carriers"] >= a.min_cell]
        print(f"\n== {s} ==  distinct variant sites seen in the region: {len(agg)}; "
              f"of the 16 targets: {len(tgt)}; NOT targets: {len(oth)} (carried by >= {a.min_cell} samples: {len(big)})")
        print("  top non-target sites by carriers: pos ref alt | carriers (het/hom) | carriers who carry ALL/SOME/NONE of the targets")
        for x in sorted(big, key=lambda x: -agg[x]["carriers"])[:10]:
            c = agg[x]
            print(f"  {x[0]} {x[1]} {x[2]} | {c['carriers']} ({c['het']}/{c['hom']}) | "
                  f"{c['all']}/{c['some']}/{c['none']}")


if __name__ == "__main__":
    main()
