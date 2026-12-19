# -*- coding: utf-8 -*-
"""43 · 核第五轮审稿的两项 P1

A. rs143383 的 2,469 族 BH 存活 46 个里，有没有被 S2a 标为 soft 的终点？
B. rs4252548 的 60 软组织族，最小 q 到底是 0.51（2,464 全局）还是 0.32（60 族内）？
"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S2A = os.path.join(ROOT, "manuscript", "Table_S2a_index_variant.tsv")
SUM143 = os.path.join(ROOT, "data", "raw", "dir3_out", "full_phenome_summary.tsv")
PHEN425 = os.environ.get("FINNGEN_RS4252548_PHENOME",
                          r"E:\deepseek2\MR_骨靶点\方向3_浏览器截断\out\full_phenome_2469.tsv")


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def bh_q(ps, q=0.05):
    """返回 {index: q值}，按 BH step-up 单调化。"""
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
    # A
    s2a = {r["endpoint"]: r for r in read_tsv(S2A)}
    rows = [r for r in read_tsv(SUM143) if r["p"].strip() not in ("", "NA")]
    ps = [float(r["p"]) for r in rows]
    qs = bh_q(ps)
    surv = [(rows[i]["endpoint"], qs[i]) for i in range(len(rows)) if qs[i] <= 0.05]
    print("A. rs143383 BH survivors:", len(surv))
    soft_hits = [(e, q) for e, q in surv if e in s2a and s2a[e]["tissue_class"].startswith("soft")]
    print("   survivors classified soft in S2a:", soft_hits)
    print("   of which", len(soft_hits), "endpoints")
    for e, q in soft_hits:
        r = s2a[e]
        print("     %-32s class=%s OR=%s" % (e, r["tissue_class"], r["OR"]))
    # 46 存活里，22 关节/脊柱 的口径
    print("   total survivors with class label:", sum(1 for e, _ in surv if e in s2a))

    # B
    p425 = read_tsv(PHEN425)
    by_ep = {r["endpoint"]: r for r in p425}
    soft58 = [e for e, r in s2a.items() if r["tissue_class"].startswith("soft")]
    extra = ["M13_IMPINGEMENT", "M13_TORTICOLLIS"]
    fam60 = [e for e in soft58 + extra if e in by_ep and by_ep[e]["p"].strip() not in ("", "NA")]
    print("\nB. soft family size:", len(fam60))
    ps60 = [float(by_ep[e]["p"]) for e in fam60]
    q60 = bh_q(ps60)
    pairs = sorted(zip(fam60, ps60, q60), key=lambda x: x[1])
    print("   min q within the 60 family:", round(min(q60), 4))
    print("   top 3:", [(e, round(p, 5), round(q, 4)) for e, p, q in pairs[:3]])
    # 全局 2,464 族下的 q（注意：qall 的下标对应过滤后的 allp，不能拿 p425 的下标去取）
    valid = [r for r in p425 if r["p"].strip() not in ("", "NA")]
    allp = [float(r["p"]) for r in valid]
    qall = bh_q(allp)
    idx = {r["endpoint"]: i for i, r in enumerate(valid)}
    qsoft = [qall[idx[e]] for e in fam60 if e in idx]
    print("   all-phenome family size:", len(allp))
    print("   min q among the 60 under the 2,464-endpoint family:", round(min(qsoft), 4))
    print("   visible in 60 family:", sum(1 for p in ps60 if p < 0.05))


if __name__ == "__main__":
    main()
