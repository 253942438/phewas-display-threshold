# -*- coding: utf-8 -*-
"""36 · BY（Benjamini-Yekutieli）依赖稳健敏感性分析

背景：FinnGen 终点高度嵌套（M13_ARTHROSIS ⊃ ..._KNEE ⊃ PRIM_KNEEARTHROSIS ...），
BH 的独立/PRDS 假设不成立，按 Benjamini & Yekutieli (2001) 用 c(m)=sum(1/i) 校正。

输入（只读）：
  data/raw/dir3_out/full_phenome/rs143383_phenome.tsv        rs143383 全表型组（本工作台）
  E:/deepseek2/MR_骨靶点/方向3_浏览器截断/out/full_phenome_2469.tsv   rs4252548 全表型组（方向3）
输出：
  results/by_sensitivity.csv

用法：python scripts/36_by_sensitivity.py
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RS143383 = os.path.join(ROOT, "data", "raw", "dir3_out", "full_phenome", "rs143383_phenome.tsv")
RS4252548 = os.environ.get("FINNGEN_RS4252548_PHENOME",
                          r"E:\deepseek2\MR_骨靶点\方向3_浏览器截断\out\full_phenome_2469.tsv")
OUT = os.path.join(ROOT, "results", "by_sensitivity.csv")
Q = 0.05


def read_p(path, p_col):
    ps = []
    with open(path, encoding="utf-8") as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r, None)
        for row in r:
            if len(row) <= p_col:
                continue
            v = row[p_col].strip()
            if v in ("", "NA", "nan", "None"):
                continue
            ps.append(float(v))
    return ps


def bh_stepup(ps, q=Q):
    """BH step-up：最大的 i 满足 p(i) <= q*i/m。"""
    m = len(ps)
    k = 0
    for i, p in enumerate(sorted(ps), 1):
        if p <= q * i / m:
            k = i
    return k


def by_stepup(ps, q=Q):
    """BY step-up：最大的 i 满足 p(i) <= q*i/(m*c(m))。"""
    m = len(ps)
    c = sum(1.0 / i for i in range(1, m + 1))
    k = 0
    for i, p in enumerate(sorted(ps), 1):
        if p <= q * i / (m * c):
            k = i
    return k, c


def analyse(name, ps, extra=None):
    m = len(ps)
    displayed = sum(1 for p in ps if p < Q)
    bh = bh_stepup(ps)
    by, c = by_stepup(ps)
    print(f"{name}: m={m} displayed={displayed} BH={bh} ({bh/displayed:.1%}) "
          f"BY={by} ({by/displayed:.1%}) c(m)={c:.3f}")
    return {
        "variant": name,
        "n_tests": m,
        "n_displayed": displayed,
        "bh_survivors": bh,
        "bh_pct_of_displayed": round(100.0 * bh / displayed, 1),
        "by_survivors": by,
        "by_pct_of_displayed": round(100.0 * by / displayed, 1),
        "c_m": round(c, 3),
        **(extra or {}),
    }


def main():
    rows = []
    p143 = read_p(RS143383, 5)          # 列: endpoint ref alt beta se p rsid
    rows.append(analyse("rs143383", p143))
    p425 = read_p(RS4252548, 8)         # 列: ... beta(6) se(7) p(8)
    if len(p425) != 2464:
        print(f"WARNING: rs4252548 m={len(p425)}，稿件写 2,464")
    rows.append(analyse("rs4252548", p425))

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
