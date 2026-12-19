# -*- coding: utf-8 -*-
"""46 · 未筛选对照 rs9657048 的 79 终点面板结果（可复算）

背景：稿件 §3.4 用了"未筛选的频率匹配对照 rs9657048 产生 5/79 名义关联、
其中 4 个在软组织、方向 1 保护 3 风险"，但此前只有一次性脚本，存档里无法复算。
本脚本从 data/raw/dir3_out/nullpanel_random/*.tsv（每个终点一个 FinnGen 汇总统计行）重建。

列（无表头）：chrom pos ref alt rsids nearest_genes pval mlogp beta sebeta ...

输出：results/unscreened_comparator.csv（79 行 + 汇总打印）
用法：python scripts/46_unscreened_comparator.py
"""
import csv
import glob
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAWDIR = os.path.join(ROOT, "data", "raw", "dir3_out", "nullpanel_random")
S2A = os.path.join(ROOT, "manuscript", "Table_S2a_index_variant.tsv")
OUT = os.path.join(ROOT, "results", "unscreened_comparator.csv")
Q = 0.05


def classes():
    with open(S2A, encoding="utf-8") as fh:
        return {r["endpoint"]: r["tissue_class"] for r in csv.DictReader(fh, delimiter="\t")}


def main():
    cls = classes()
    rows = []
    for path in sorted(glob.glob(os.path.join(RAWDIR, "*.tsv"))):
        ep = os.path.basename(path)[:-4]
        if ep not in cls:
            continue
        with open(path, encoding="utf-8", errors="replace") as fh:
            line = fh.readline().rstrip("\n")
        f = line.split("\t")
        if len(f) < 10:
            continue
        rsid, p, beta, se = f[4], float(f[6]), float(f[8]), float(f[9])
        rows.append({
            "endpoint": ep,
            "tissue_class": cls[ep],
            "rsid": rsid,
            "beta": beta,
            "se": se,
            "OR": round(math.exp(beta), 4),
            "p": p,
            "nominal": float(p) < Q,
            "direction": "protective" if beta < 0 else "risk",
        })

    assert len(rows) == 79, f"expected 79 endpoints, got {len(rows)}"
    nom = [r for r in rows if r["nominal"]]
    soft = [r for r in nom if r["tissue_class"].startswith("soft")]
    prot = [r for r in soft if r["direction"] == "protective"]
    print(f"endpoints: {len(rows)}  nominal: {len(nom)} ({100*len(nom)/len(rows):.1f}%)")
    print(f"soft-tissue nominal: {len(soft)}  protective {len(prot)} / risk {len(soft)-len(prot)}")
    for r in nom:
        print("   %-32s %-12s OR=%-7s p=%-8s %s" %
              (r["endpoint"], r["tissue_class"], r["OR"], r["p"], r["direction"]))

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
