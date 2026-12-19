# -*- coding: utf-8 -*-
"""40 · 核查并计算审稿提出的争议量（只读输入，输出到 results/）

计算：
  1. 79 面板各族（index rs4252548 / comparator rs2470187）的 BH 与 BY 存活数
  2. 软组织名义命中的方向构成（保护/风险）
  3. 全表型组：二分类终点中位 |logOR|（全体 vs 可见）
  4. 58 族之外被 60 族补入的两个终点（M13_IMPINGEMENT / M13_TORTICOLLIS）的效应
输出：results/panel_by_sensitivity.csv、results/phenome_effectsize_check.csv
"""
import csv
import os
import statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MS = os.path.join(ROOT, "manuscript")
PHEN = os.environ.get("FINNGEN_RS4252548_PHENOME",
                      r"E:\deepseek2\MR_骨靶点\方向3_浏览器截断\out\full_phenome_2469.tsv")
OUT1 = os.path.join(ROOT, "results", "panel_by_sensitivity.csv")
OUT2 = os.path.join(ROOT, "results", "phenome_effectsize_check.csv")
Q = 0.05


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def bh(ps, q=Q):
    m = len(ps)
    return max([i for i, p in enumerate(sorted(ps), 1) if p <= q * i / m], default=0)


def by(ps, q=Q):
    m = len(ps)
    c = sum(1.0 / i for i in range(1, m + 1))
    return max([i for i, p in enumerate(sorted(ps), 1) if p <= q * i / (m * c)], default=0), c


def panel(name, path):
    rows = [r for r in read_tsv(path) if r["p"].strip() not in ("", "NA")]
    ps = [float(r["p"]) for r in rows]
    nb, c = by(ps)
    nbh = bh(ps)
    soft = [r for r in rows if r["tissue_class"].startswith("soft") and float(r["p"]) < Q]
    cart = [r for r in rows if r["tissue_class"].startswith("cart") and float(r["p"]) < Q]
    prot = sum(1 for r in soft if float(r["OR"]) < 1)
    print(f"{name}: m={len(rows)} nominal={len(ps) and sum(1 for p in ps if p < Q)} "
          f"BH={nbh} BY={nb} c(m)={c:.3f} | soft nominal={len(soft)} (protect {prot}/risk {len(soft)-prot}) "
          f"cart nominal={len(cart)}")
    return {"variant": name, "n_tests": len(rows),
            "n_nominal": sum(1 for p in ps if p < Q),
            "bh_survivors": nbh, "by_survivors": nb, "c_m": round(c, 3),
            "soft_nominal": len(soft), "soft_protective": prot, "soft_risk": len(soft) - prot,
            "cart_nominal": len(cart)}


def main():
    rows = [
        panel("rs4252548 panel79", os.path.join(MS, "Table_S2a_index_variant.tsv")),
        panel("rs2470187 panel79", os.path.join(MS, "Table_S2b_negative_control.tsv")),
    ]
    with open(OUT1, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", OUT1)

    # 全表型组：二分类终点中位 |logOR|
    pr = read_tsv(PHEN)
    valid = [r for r in pr if r["p"].strip() not in ("", "NA")]
    binary = [r for r in valid if not r["endpoint"].endswith("_IRN")]
    print(f"\nphenome: rows={len(pr)} valid={len(valid)} binary={len(binary)}")
    vis_all = [r for r in valid if float(r["p"]) < Q]
    vis_bin = [r for r in binary if float(r["p"]) < Q]
    med = lambda rs: st.median([abs(float(r["beta"])) for r in rs])
    out = [
        {"scope": "binary", "n": len(binary), "median_abs_logOR_all": round(med(binary), 4),
         "n_visible": len(vis_bin), "median_abs_logOR_visible": round(med(vis_bin), 4),
         "ratio": round(med(vis_bin) / med(binary), 2)},
        {"scope": "all valid", "n": len(valid), "median_abs_logOR_all": round(med(valid), 4),
         "n_visible": len(vis_all), "median_abs_logOR_visible": round(med(vis_all), 4),
         "ratio": round(med(vis_all) / med(valid), 2)},
    ]
    with open(OUT2, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for o in out:
        print(o)
    print("wrote", OUT2)

    # 60 族补入的两个终点
    print("\n58 族之外、60 族补入的终点：")
    for e in ("M13_IMPINGEMENT", "M13_TORTICOLLIS"):
        hit = [r for r in pr if r["endpoint"] == e]
        if hit:
            r = hit[0]
            print(f"  {e}: OR={r['or']} p={r['p']}")


if __name__ == "__main__":
    main()
