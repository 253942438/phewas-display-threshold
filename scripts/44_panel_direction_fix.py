# -*- coding: utf-8 -*-
"""44 · 台账修正：面板方向列重算 + 60 族最小调整 p 落表

原因（第五轮复审 P2-11 / P1-2）：
  · results/panel79_index_vs_null.csv 的 direction 列仍写 "6/7 protective"，与 Table 2 的
    4 保护 / 3 风险 冲突；
  · 正文原写 60 族 "smallest q of 0.51"，无法从数据复算。

输出：results/panel79_index_vs_null.csv（重写 direction）
      results/phenome_soft_q.csv
用法：python scripts/44_panel_direction_fix.py
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MS = os.path.join(ROOT, "manuscript")
ORIG = os.path.join(ROOT, "results", "panel79_index_vs_null.csv")
OUT_Q = os.path.join(ROOT, "results", "phenome_soft_q.csv")
PHEN = r"E:\deepseek2\MR_骨靶点\方向3_浏览器截断\out\full_phenome_2469.tsv"
Q = 0.05


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def direction(path):
    rows = [r for r in read_tsv(path) if r["p"].strip() not in ("", "NA")
            and r["tissue_class"].startswith("soft") and float(r["p"]) < Q]
    prot = sum(1 for r in rows if float(r["OR"]) < 1)
    return len(rows), prot, len(rows) - prot


def bh_q(ps):
    m = len(ps)
    order = sorted(range(m), key=lambda i: ps[i])
    qv = [1.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        v = min(prev, ps[i] * m / rank)
        qv[i] = v
        prev = v
    return qv


def main():
    # 1) 面板方向
    n_i, p_i, r_i = direction(os.path.join(MS, "Table_S2a_index_variant.tsv"))
    n_c, p_c, r_c = direction(os.path.join(MS, "Table_S2b_negative_control.tsv"))
    print("index soft nominal %d: %d protective / %d risk" % (n_i, p_i, r_i))
    print("comparator soft nominal %d: %d protective / %d risk" % (n_c, p_c, r_c))

    with open(ORIG, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    cols = list(rows[0].keys())
    for r in rows:
        if r["variant"].startswith("index"):
            r["direction"] = "%d protective / %d risk" % (p_i, r_i)
        else:
            r["direction"] = "%d protective / %d risk" % (p_c, r_c)
    with open(ORIG, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("rewrote", ORIG)

    # 2) 60 族最小调整 p
    s2a = {r["endpoint"]: r for r in read_tsv(os.path.join(MS, "Table_S2a_index_variant.tsv"))}
    phen = [r for r in read_tsv(PHEN) if r["p"].strip() not in ("", "NA")]
    by_ep = {r["endpoint"]: r for r in phen}
    soft58 = [e for e, r in s2a.items() if r["tissue_class"].startswith("soft")]
    fam60 = [e for e in soft58 + ["M13_IMPINGEMENT", "M13_TORTICOLLIS"] if e in by_ep]
    assert len(fam60) == 60, len(fam60)
    ps60 = [float(by_ep[e]["p"]) for e in fam60]
    q60 = bh_q(ps60)
    allp = [float(r["p"]) for r in phen]
    qall = bh_q(allp)
    pi = {r["endpoint"]: k for k, r in enumerate(phen)}
    q_global = [qall[pi[e]] for e in fam60]

    out = [{"family": "60 soft-tissue endpoints", "n_tests": 60,
            "n_visible": sum(1 for p in ps60 if p < Q),
            "min_q": round(min(q60), 4)},
           {"family": "2,464 phenome-wide", "n_tests": len(allp),
            "n_visible": sum(1 for p in allp if p < Q),
            "min_q": round(min(q_global), 4)}]
    with open(OUT_Q, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for o in out:
        print(o)
    print("wrote", OUT_Q)


if __name__ == "__main__":
    main()
