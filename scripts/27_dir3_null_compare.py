# -*- coding: utf-8 -*-
"""方向3：阴性对照变异（rs2470187）× 79 终点面板 vs IL-11 面板 对比"""
import csv
import glob
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
NULLDIR = os.path.join(HERE, "dir3", "nullpanel")
PANEL = os.path.join(r"E:\deepseek2\MR_骨靶点\方向2_预检数据", "endpoint_effects_full.tsv")
COLS = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp",
        "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"]
POS = 51360817


def read_null(path):
    for line in open(path, encoding="utf-8", errors="replace"):
        f_ = line.rstrip("\n").split("\t")
        if len(f_) < 11:
            continue
        try:
            if int(f_[1]) == POS:
                return dict(zip(COLS, f_))
        except ValueError:
            continue
    return None


# 面板定义（class）
panel = {}
with open(PANEL, encoding="utf-8", errors="replace") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        panel[r["phenocode"]] = r

null_rows = []
for path in glob.glob(os.path.join(NULLDIR, "*.tsv")):
    ep = os.path.basename(path)[:-4]
    d = read_null(path)
    if d is None:
        continue
    p = float(d["pval"])
    b = float(d["beta"])
    null_rows.append(dict(ep=ep, p=p, beta=b, cls=panel.get(ep, {}).get("class", "?")))

print("null variant endpoints:", len(null_rows))
vis = [r for r in null_rows if r["p"] < 0.05]
print("p<0.05: %d (%.1f%%)  [null expectation %.1f]" % (len(vis), 100.0 * len(vis) / len(null_rows), 0.05 * len(null_rows)))

# BH-FDR
ps = sorted(r["p"] for r in null_rows)
n = len(ps)
q = 0.05
bh = 0
for i, p in enumerate(ps, 1):
    if p <= q * i / n:
        bh = i
print("BH-FDR<0.05: %d" % bh)

import collections
byc = collections.defaultdict(lambda: [0, 0])
for r in null_rows:
    byc[r["cls"]][0] += 1
    if r["p"] < 0.05:
        byc[r["cls"]][1] += 1
for c, (tot, v) in byc.items():
    print("  %-16s n=%-3d visible=%d" % (c, tot, v))

prot = sum(1 for r in vis if r["beta"] < 0)
print("visible 中保护方向: %d/%d" % (prot, len(vis)))
for r in sorted(vis, key=lambda x: x["p"]):
    print("   %-34s %-14s p=%.4g beta=%+.4f" % (r["ep"], r["cls"], r["p"], r["beta"]))
