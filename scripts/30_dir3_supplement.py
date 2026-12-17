# -*- coding: utf-8 -*-
"""补充表 S1 / S2"""
import csv
import glob
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "manuscript_dir3")
os.makedirs(OUT, exist_ok=True)
PANEL = os.path.join(r"E:\deepseek2\MR_骨靶点\方向2_预检数据", "endpoint_effects_full.tsv")
NULLDIR = os.path.join(HERE, "dir3", "nullpanel")
POS_NULL = 51360817
COLS = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp",
        "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"]

# S1
s1src = os.path.join(HERE, "dir3", "blank_validation.tsv")
s1 = list(csv.DictReader(open(s1src, encoding="utf-8"), delimiter="\t"))
with open(os.path.join(OUT, "Table_S1_masked_validation.tsv"), "w", encoding="utf-8") as f:
    f.write("endpoint\traw_p_value\tclassified_as\n")
    for r in s1:
        p = r["p"]
        f.write("%s\t%s\t%s\n" % (r["phenocode"], p, "p > 0.05" if p and float(p) > 0.05 else "p <= 0.05"))

# S2
panel = {}
with open(PANEL, encoding="utf-8", errors="replace") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        panel[r["phenocode"]] = r

null = {}
for path in glob.glob(os.path.join(NULLDIR, "*.tsv")):
    ep = os.path.basename(path)[:-4]
    for line in open(path, encoding="utf-8", errors="replace"):
        f_ = line.rstrip("\n").split("\t")
        if len(f_) < 11:
            continue
        try:
            if int(f_[1]) == POS_NULL:
                rec = dict(zip(COLS, f_))
                b, se = float(rec["beta"]), float(rec["sebeta"])
                null[ep] = (math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se), float(rec["pval"]))
                break
        except ValueError:
            continue

rows_a, rows_b = [], []
for ep, r in panel.items():
    cls = r["class"]
    rows_a.append((cls, ep, r["phenotype"],
                   "%.3f" % float(r["or"]), "%.3f" % float(r["ci_low"]), "%.3f" % float(r["ci_high"]),
                   "%.3g" % float(r["p"]),
                   ("%.3g" % float(r["fdr"])) if r["fdr"] not in ("", "NA") else "NA"))
    if ep in null:
        o, lo, hi, p = null[ep]
        rows_b.append((cls, ep, r["phenotype"], "%.3f" % o, "%.3f" % lo, "%.3f" % hi, "%.3g" % p, "NA"))

rows_a.sort(key=lambda x: (x[0], x[1]))
rows_b.sort(key=lambda x: (x[0], x[1]))
hdr = "tissue_class\tendpoint\tphenotype\tOR\tCI_low\tCI_high\tp\tFDR\n"
with open(os.path.join(OUT, "Table_S2a_index_variant.tsv"), "w", encoding="utf-8") as f:
    f.write(hdr)
    for x in rows_a:
        f.write("\t".join(x) + "\n")
with open(os.path.join(OUT, "Table_S2b_negative_control.tsv"), "w", encoding="utf-8") as f:
    f.write(hdr)
    for x in rows_b:
        f.write("\t".join(x) + "\n")
print("S1 rows:", len(s1), " S2a rows:", len(rows_a), " S2b rows:", len(rows_b))
