#!/usr/bin/env python3
"""Do carriers of the 16-variant MAPT 3'UTR block also carry the usual H1/H2 tag-SNP alleles? COUNTS ONLY, no IDs.

Tag SNPs: 10 MAPT SNVs from Table 1 of PMC11138017 that separate H1 from H2 (GRCh38; reference = H1, ALT = H2 allele).
Not used: the sub-haplotype-flagged markers (rs1467967, rs242557, rs3785883, rs2471738, rs7521), whose alleles also differ
between H1 sub-haplotypes, and the rare coding H2D variants. The block itself is chr17:46025034-46027234.
Output: (1) per set x group x haplotype status (all 16 / none / some, from per_subject.private.tsv), people with the H2 (ALT)
allele at >= 80% / <= 20% of the markers; (1b) among people who look H2, the H2 sub-type from 5 LRRC37A2/NSF markers
(ALT = H2D; H1 and H2.1 both carry the reference allele there); (2) per marker, people het (0/1), hom (1/1), or with no ALT call. Per-sample VCFs hold only non-reference calls that passed PASS, DP>=10, GQ>=20,
so 'no alt call' means hom-ref OR filtered out/uncovered; it is not proven hom-ref. Cells < --min-cell are shown as '<N'.
Also prints the REF/ALT actually seen in the VCFs so the positions can be sanity-checked.
Usage: python scripts/h1h2_tag_check.py --sheet SHEET --standardised DIR --per-subject P --out OUT.tsv
"""
import argparse
import csv
import os
import subprocess
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "workflow", "scripts"))
import sheetlib  # noqa: E402

# (name, chrom, GRCh38 pos, H1/reference allele, H2 allele); from Table 1 of PMC11138017. Reference GRCh38 carries H1.
# Only MAPT SNVs that separate H1 from H2 (NOT the sub-haplotype-flagged rs1467967/rs242557/rs3785883/rs2471738/rs7521,
# whose alleles also differ between H1 sub-haplotypes; NOT the rare coding H2D variants).
SNPS = [("rs17563986", "chr17", 45913906, "A", "G"), ("rs17649553", "chr17", 45917282, "C", "T"),
        ("rs17650901", "chr17", 45962325, "A", "G"), ("rs1800547", "chr17", 45974480, "A", "G"),
        ("rs17651213", "chr17", 45974558, "G", "A"), ("rs1981997", "chr17", 45979401, "G", "A"),
        ("rs10445337", "chr17", 45990034, "T", "C"), ("rs1052553", "chr17", 45996523, "A", "G"),
        ("rs8070723", "chr17", 46003698, "A", "G"), ("rs9468", "chr17", 46024197, "T", "C")]
# H2 sub-haplotype markers (LRRC37A2/NSF, footnote c of Table 1): H1 and H2.1 carry the reference allele, H2D carries the
# ALT allele. So an ALT here points to H2D; none (in someone who is H2) points to H2.1 (or filtered-out calls).
SUBSNPS = [("rs199457", "chr17", 46718103, "C", "T"), ("rs199456", "chr17", 46720553, "C", "T"),
           ("rs199451", "chr17", 46724418, "G", "A"), ("rs199448", "chr17", 46731635, "A", "G"),
           ("rs199533", "chr17", 46751565, "G", "A")]


def set_name(site, data_type):
    return f"{site}_{data_type}".lower()


def label(gt):
    al = gt.replace("|", "/").split("/")
    if al == ["1", "1"]:
        return "hom"
    if sorted(al) == ["0", "1"]:
        return "het"
    return "other"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--standardised", required=True)
    ap.add_argument("--per-subject", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--out-sample", default=None,
                    help="PRIVATE per-person CSV (has subject IDs; keep on the cluster, never share)")
    a = ap.parse_args()
    people = []                        # one dict per person per set, for --out-sample

    hap = {}
    with open(a.per_subject, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k, n = int(r["n_carried"]), int(r["n_targets"])
            hap[(r["subject_id"], r["set"])] = "all 16" if k == n else ("none" if k == 0 else "some")

    counts = defaultdict(Counter)      # (set, group, hap, snp) -> Counter(label)
    totals = Counter()                 # (set, group, hap) -> n
    seen = defaultdict(Counter)        # snp -> Counter("REF>ALT")
    score = defaultdict(Counter)       # (set, group, hap) -> Counter(person category by number of H2 alleles)
    sub = defaultdict(Counter)         # (set, group, hap) -> Counter(H2 sub-type call), people who look H2 only
    hi_cut, lo_cut = (4 * len(SNPS) + 4) // 5, len(SNPS) // 5     # >=80% / <=20% of the markers
    for r in sheetlib.read_rows(a.sheet):
        s = set_name(r["site"], r["data_type"])
        vcf = os.path.join(a.standardised, s, f"{r['subject']}.small.vcf.gz")
        if not os.path.exists(vcf + ".tbi"):
            continue
        h = hap.get((r["subject"], s), "none")
        totals[(s, r["group"], h)] += 1
        n_h2 = n_h2d = 0
        gts = {}                       # marker -> het / hom / other / "" (no alt call)
        for name, chrom, pos, h1, h2 in SNPS + SUBSNPS:
            p = subprocess.run(["bcftools", "query", "-r", f"{chrom}:{pos}-{pos}", "-f",
                                "%POS\t%REF\t%ALT[\t%GT]\n", vcf], capture_output=True, text=True)
            if p.returncode != 0:
                raise RuntimeError("bcftools query failed (VCF unreadable or not indexed)")
            lab = "no alt call"
            for line in p.stdout.splitlines():
                f = line.split("\t")
                if len(f) > 3 and int(f[0]) == pos and f[2] == h2:
                    lab = label(f[3])
                    seen[name][f"{f[1]}>{f[2]}"] += 1
            counts[(s, r["group"], h, name)][lab] += 1
            gts[name] = "" if lab == "no alt call" else lab
            if lab in ("het", "hom", "other"):
                if (name, chrom, pos, h1, h2) in SUBSNPS:
                    n_h2d += 1
                else:
                    n_h2 += 1
        cat = f"mostly H2 (>= {hi_cut} of {len(SNPS)} markers)" if n_h2 >= hi_cut else (
            f"mostly H1 (<= {lo_cut} of {len(SNPS)})" if n_h2 <= lo_cut else "in between")
        score[(s, r["group"], h)][cat] += 1
        subtype = ""
        if n_h2 >= hi_cut:        # sub-type only asked of people who look H2
            subtype = ("H2D-like (>= 4 of 5 sub-markers)" if n_h2d >= 4 else (
                "no H2D allele (H2.1, or calls filtered out)" if n_h2d == 0 else "in between (1-3 of 5)"))
            sub[(s, r["group"], h)][subtype] += 1
        n_hom = sum(1 for n_, *_ in SNPS if gts[n_] == "hom")
        if n_h2 >= hi_cut:
            geno = "H2/H2 (mostly homozygous H2 alleles)" if n_hom * 2 >= n_h2 else "H1/H2 (mostly heterozygous)"
        elif n_h2 <= lo_cut:
            geno = "H1/H1 (or filtered)" if n_h2 == 0 else f"H1/H1-like ({n_h2} stray H2 call)"
        else:
            geno = "mixed markers"
        people.append({"subject_id": r["subject"], "group": r["group"], "set": s, "haplotype_status_16": h,
                       "n_clade_markers_with_H2_allele": n_h2, "n_clade_markers_hom": n_hom,
                       "clade_genotype": geno, "n_H2D_submarkers": n_h2d, "h2_subtype": subtype,
                       **{f"{n_}_{h2_}": gts[n_] for n_, _, _, _, h2_ in SNPS + SUBSNPS}})

    def cell(n):
        return f"<{a.min_cell}" if 0 < n < a.min_cell else str(n)

    # Table 1: one line per person category, per set x group x haplotype status
    cats = [f"mostly H2 (>= {hi_cut} of {len(SNPS)} markers)", "in between", f"mostly H1 (<= {lo_cut} of {len(SNPS)})"]
    out = ["\t".join(["set", "group", "haplotype", "n_samples"] + cats)]
    for key in sorted(totals):
        out.append("\t".join([key[0], key[1], key[2], cell(totals[key])] + [cell(score[key][c]) for c in cats]))
    # Table 1b: H2 sub-type among people who look H2
    scats = ["H2D-like (>= 4 of 5 sub-markers)", "in between (1-3 of 5)", "no H2D allele (H2.1, or calls filtered out)"]
    out += ["", "H2 sub-type, people who look H2 only (H2D allele = alt at rs199457/456/451/448/533):",
            "\t".join(["set", "group", "haplotype", "n_looks_H2"] + scats)]
    for key in sorted(sub):
        out.append("\t".join([key[0], key[1], key[2], cell(sum(sub[key].values()))] + [cell(sub[key][c]) for c in scats]))
    # Table 2: per marker (long format)
    out += ["", "\t".join(["set", "group", "haplotype", "n_samples", "marker", "H2_allele", "H2_het", "H2_hom",
                           "no_alt_call"])]
    for key in sorted(totals):
        for name, _, _, _, h2 in SNPS + SUBSNPS:
            c = counts[(key[0], key[1], key[2], name)]
            out.append("\t".join([key[0], key[1], key[2], cell(totals[key]), name, h2, cell(c["het"]),
                                  cell(c["hom"]), cell(c["no alt call"] + c["other"])]))
    with open(a.out, "w") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))
    print("\nREF>ALT actually seen in carriers (sanity check; expected H1>H2 allele in brackets):")
    for name, _, pos, h1, h2 in SNPS + SUBSNPS:
        print(f"  {name} chr17:{pos} [{h1}>{h2}]: {dict(seen[name])}")
    print(f"\nwrote {a.out} (counts only; cells < {a.min_cell} suppressed)")
    if a.out_sample:
        cols = list(people[0].keys()) if people else []
        with open(a.out_sample, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(sorted(people, key=lambda x: (x["set"], x["group"], x["subject_id"])))
        print(f"wrote {a.out_sample}: {len(people)} rows, one per person per set (PRIVATE: has subject IDs)")


if __name__ == "__main__":
    main()
