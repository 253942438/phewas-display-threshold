# -*- coding: utf-8 -*-
"""panel79 效应量中位数（表 2 / 3.3 用）"""
import csv, math, os, statistics as st
PANEL = r"E:\deepseek2\MR_骨靶点\方向2_预检数据\endpoint_effects_full.tsv"
RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
rows = list(csv.DictReader(open(PANEL, encoding="utf-8", errors="replace"), delimiter="\t"))
for r in rows:
    r["or"] = float(r["or"]); r["p"] = float(r["p"])
vis = [r for r in rows if r["p"] < 0.05]
med_all = st.median([abs(math.log(r["or"])) for r in rows])
med_vis = st.median([abs(math.log(r["or"])) for r in vis])
with open(os.path.join(RES, "panel79_effectsize.csv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["n_endpoints", "n_nominal", "median_abs_logOR_all", "median_abs_logOR_visible", "ratio"])
    w.writerow([len(rows), len(vis), "%.4f" % med_all, "%.4f" % med_vis, "%.2f" % (med_vis / med_all)])
print("all=%.4f visible=%.4f ratio=%.2f" % (med_all, med_vis, med_vis / med_all))
