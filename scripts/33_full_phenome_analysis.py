# -*- coding: utf-8 -*-
"""全表型组分析：rs143383 的 2,469 个终点 → 可见集 vs FDR 存活集"""
import math
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "dir3", "full_phenome", "rs143383_phenome.tsv")
OUT = os.path.join(HERE, "dir3", "full_phenome_summary.tsv")


def main():
    tested, not_tested, rows = 0, 0, []
    with open(SRC, encoding="utf-8") as f:
        next(f, None)
        for line in f:
            f_ = line.rstrip("\n").split("\t")
            if len(f_) < 7:
                continue
            ep, ref, alt, beta, se, p, rs = f_[:7]
            if beta in ("NA", ""):
                not_tested += 1
                continue
            try:
                b, s, pv = float(beta), float(se), float(p)
            except ValueError:
                not_tested += 1
                continue
            tested += 1
            rows.append((ep, b, s, pv))

    rows.sort(key=lambda r: r[3])
    n = len(rows)
    # BH-FDR
    q = 0.05
    thresh = 0
    for i, r in enumerate(rows, 1):
        if r[3] <= q * i / n:
            thresh = i
    visible = [r for r in rows if r[3] < 0.05]
    print("tested=%d not_tested=%d" % (tested, not_tested))
    print("nominal p<0.05: %d (%.1f%%)" % (len(visible), 100.0 * len(visible) / n))
    print("BH-FDR<0.05: %d" % thresh)
    if visible:
        surv = sum(1 for r in rows[:thresh] if r[0] in {v[0] for v in visible})
        print("survival of visible set: %d/%d = %.1f%%" % (surv, len(visible), 100.0 * surv / len(visible)))
        print("median |beta| visible = %.4f, all = %.4f" % (
            statistics.median([abs(r[1]) for r in visible]),
            statistics.median([abs(r[1]) for r in rows])))
        print("\nFDR-surviving endpoints:")
        for r in rows[:thresh]:
            print("   %-40s beta=%+.4f p=%.2e" % (r[0], r[1], r[3]))

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("endpoint\tbeta\tse\tp\trand_visible\trand_fdr\n")
        surv_set = {r[0] for r in rows[:thresh]}
        vis_set = {r[0] for r in visible}
        for ep, b, s, p in rows:
            f.write("%s\t%.6f\t%.6f\t%.4g\t%d\t%d\n" % (
                ep, b, s, p, 1 if ep in vis_set else 0, 1 if ep in surv_set else 0))
    print("\nsaved ->", OUT)


if __name__ == "__main__":
    main()
