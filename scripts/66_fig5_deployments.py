# -*- coding: utf-8 -*-
"""66 · Fig. 5：各 PheWeb 部署"返回可用统计量的终点比例"

数据：results/r12_api_audit.csv（FinnGen R12 四个变异）、results/other_pheweb_audit.csv（其他部署）
输出：figures/Fig5_deployments.png
用法：python scripts/66_fig5_deployments.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "figures", "Fig5_deployments.png")

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.8, "savefig.dpi": 400})
FIN = "#c53030"
OTH = "#2b6cb0"


def main():
    with open(os.path.join(RES, "r12_api_audit.csv"), encoding="utf-8") as fh:
        fin = list(csv.DictReader(fh))
    with open(os.path.join(RES, "other_pheweb_audit.csv"), encoding="utf-8") as fh:
        oth = list(csv.DictReader(fh))

    labels, values, colors, notes = [], [], [], []
    for r in fin:
        labels.append("FinnGen %s" % r["rsid"])
        values.append(float(r["pct_shown"].rstrip("%")))
        colors.append(FIN)
        notes.append("%.1f%%" % float(r["pct_shown"].rstrip("%")))
    for r in oth:
        labels.append("%s" % r["instance"])
        values.append(float(r["pct_with_pval"]))
        colors.append(OTH)
        notes.append("%.0f%%" % float(r["pct_with_pval"]))

    fig, ax = plt.subplots(figsize=(6.5, 3.0))
    y = range(len(labels))
    ax.barh(list(y), values, color=colors, height=0.66)
    for i, (v, n) in enumerate(zip(values, notes)):
        ax.text(v + 1.5, i, n, va="center", fontsize=7)
    ax.set_yticks(list(y))
    ax.set_yticklabels(labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlim(0, 112)
    ax.set_xlabel("Endpoints returned with a retrievable statistic (%)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.axvline(100, color="0.75", lw=0.6, ls=":")
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    fig.savefig(OUT)
    plt.close(fig)
    print("wrote", OUT)
    for l, v in zip(labels, values):
        print("  %-24s %.1f%%" % (l, v))


if __name__ == "__main__":
    main()
