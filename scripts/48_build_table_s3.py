# -*- coding: utf-8 -*-
"""48 · 生成 Additional file 4（Table S3）：60 个软组织终点的 rs4252548 结果

背景：§3.8 说"60 族里 9 个可见终点全部不过校正"，但读者看不到是哪 9 个，
      58 个面板终点在 Table S2a，另 2 个（M13_IMPINGEMENT、M13_TORTICOLLIS）无处可查。

输出：manuscript/Table_S3_soft60_family.tsv
      submission/BMC_package/Additional_file_4.tsv
用法：python scripts/48_build_table_s3.py
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MS = os.path.join(ROOT, "manuscript")
S2A = os.path.join(MS, "Table_S2a_index_variant.tsv")
PHEN = r"E:\deepseek2\MR_骨靶点\方向3_浏览器截断\out\full_phenome_2469.tsv"
OUT_MS = os.path.join(MS, "Table_S3_soft60_family.tsv")
OUT_PKG = os.path.join(ROOT, "submission", "BMC_package", "Additional_file_4.tsv")
EXTRA = ("M13_IMPINGEMENT", "M13_TORTICOLLIS")
Q = 0.05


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
    with open(S2A, encoding="utf-8") as fh:
        s2a = list(csv.DictReader(fh, delimiter="\t"))
    with open(PHEN, encoding="utf-8") as fh:
        phen = [r for r in csv.DictReader(fh, delimiter="\t") if r["p"].strip() not in ("", "NA")]
    by_ep = {r["endpoint"]: r for r in phen}

    soft58 = [r["endpoint"] for r in s2a if r["tissue_class"].startswith("soft")]
    fam = soft58 + list(EXTRA)
    assert len(fam) == 60, len(fam)
    assert all(e in by_ep for e in fam), [e for e in fam if e not in by_ep]

    ps = [float(by_ep[e]["p"]) for e in fam]
    q60 = bh_q(ps)
    # 在 2,464 全表型组族里的调整 p
    qall = bh_q([float(r["p"]) for r in phen])
    pos = {r["endpoint"]: i for i, r in enumerate(phen)}

    rows = []
    for k, e in enumerate(fam):
        r = by_ep[e]
        beta = float(r["beta"])
        rows.append({
            "endpoint": e,
            "phenotype": r["phenotype"],
            "in_panel79": "yes" if e in soft58 else "no",
            "OR": round(float(r["or"]), 3),
            "CI_low": round(float(r["ci_low"]), 3),
            "CI_high": round(float(r["ci_high"]), 3),
            "p": r["p"],
            "adjusted_p_2464": "%.4g" % qall[pos[e]],
            "q_within_soft60": "%.4g" % q60[k],
            "visible": "yes" if float(r["p"]) < Q else "no",
            "direction": "protective" if beta < 0 else "risk",
        })
    rows.sort(key=lambda x: float(x["p"]))

    os.makedirs(MS, exist_ok=True)
    targets = [OUT_MS]
    if os.path.isdir(os.path.dirname(OUT_PKG)):
        targets.append(OUT_PKG)          # 发布目录里没有 submission/ 时不写
    for path in targets:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print("wrote", path)

    vis = [r for r in rows if r["visible"] == "yes"]
    print("60 endpoints; visible:", len(vis))
    print("added two (not in panel):",
          [(r["endpoint"], r["OR"], r["p"]) for r in rows if r["in_panel79"] == "no"])
    print("min adjusted_p_2464:", min(float(r["adjusted_p_2464"]) for r in rows))
    print("min q_within_soft60:", min(float(r["q_within_soft60"]) for r in rows))
    for r in vis:
        print("  %-30s p=%-10s adj=%-9s %s" %
              (r["endpoint"], r["p"], r["adjusted_p_2464"], r["direction"]))


if __name__ == "__main__":
    main()
