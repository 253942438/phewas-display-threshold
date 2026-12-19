# -*- coding: utf-8 -*-
"""42 · 重画 Fig 2（单一 79 族 BH + "pre-screened comparator" 标签）

原因：v1.7 把主分析改成单一 79 族 BH（21 存活 = 20 软骨 + 1 软组织），
      原图按类内校正上色（21 个全蓝），且面板 B 标题仍写 "Negative control"。
数据：manuscript/Table_S2a_index_variant.tsv、Table_S2b_negative_control.tsv
输出：figures/Fig2_forest.png、submission/BMC_package/Fig2.png

用法：python scripts/42_fig2_rebuild.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MS = os.path.join(ROOT, "manuscript")
OUT_FIG = os.path.join(ROOT, "figures", "Fig2_forest.png")
OUT_PKG = os.path.join(ROOT, "submission", "BMC_package", "Fig2.png")

COL = {"cartilage_bone": "#2b6cb0", "soft_core": "#dd6b20", "soft_extended": "#f6ad55"}
LAB = {"cartilage_bone": "Cartilage / bone (n=21)",
       "soft_core": "Soft tissue, core (n=43)",
       "soft_extended": "Soft tissue, extended (n=15)"}
ORDER = {"cartilage_bone": 0, "soft_core": 1, "soft_extended": 2}
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.8, "savefig.dpi": 400})


def load(path):
    rows = []
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["p"].strip() in ("", "NA"):
                continue
            rows.append({
                "cls": r["tissue_class"],
                "or_": float(r["OR"]),
                "lo": float(r["CI_low"]),
                "hi": float(r["CI_high"]),
                "p": float(r["p"]),
            })
    return rows


def bh_survivors(rows, q=0.05):
    """单一族 BH：返回存活端点的下标集合（按 p 升序的前 k 个）。"""
    m = len(rows)
    order = sorted(range(m), key=lambda i: rows[i]["p"])
    k = 0
    for rank, i in enumerate(order, 1):
        if rows[i]["p"] <= q * rank / m:
            k = rank
    return set(order[:k])


def fig2():
    idx = load(os.path.join(MS, "Table_S2a_index_variant.tsv"))
    cmp_ = load(os.path.join(MS, "Table_S2b_negative_control.tsv"))
    surv = bh_survivors(idx)
    print("index: n=%d, single-family BH survivors=%d" % (len(idx), len(surv)))
    print("  class mix:", {c: sum(1 for i in surv if idx[i]["cls"] == c)
                           for c in ("cartilage_bone", "soft_core", "soft_extended")})
    print("comparator: n=%d, nominal=%d" % (len(cmp_), sum(1 for r in cmp_ if r["p"] < 0.05)))

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 6.2), sharex=True)
    specs = [(axes[0], idx, "A  Index variant (rs4252548)", True),
             (axes[1], cmp_, "B  Pre-screened comparator (rs2470187)", False)]
    for ax, rows, title, use_bh in specs:
        rows = sorted(rows, key=lambda r: (ORDER[r["cls"]], r["or_"]))
        keep = bh_survivors(rows) if use_bh else {i for i, r in enumerate(rows) if r["p"] < 0.05}
        for i, r in enumerate(rows):
            c = COL[r["cls"]]
            ax.plot([r["lo"], r["hi"]], [i, i], color=c, lw=0.9, solid_capstyle="butt")
            sig = i in keep
            ax.plot([r["or_"]], [i], marker="o", ms=3.6 if sig else 2.6,
                    mfc=c if sig else "white", mec=c, mew=0.9)
        ax.axvline(1, color="0.35", lw=0.8, ls="--")
        ax.set_xscale("log")
        ax.set_xlim(0.35, 3.0)
        ax.set_xticks([0.4, 0.6, 1.0, 1.5, 2.0, 3.0])
        ax.set_xticklabels(["0.4", "0.6", "1.0", "1.5", "2.0", "3.0"])
        ax.set_title(title, fontsize=8, loc="left")
        ax.set_yticks([])
        ax.invert_yaxis()
        ax.set_xlabel("OR per allele (95% CI)")
        ax.spines[["top", "right"]].set_visible(False)

    axes[0].set_ylabel("79 musculoskeletal endpoints (ordered by tissue class, then effect size)")
    handles = [Patch(facecolor=COL[k], label=LAB[k]) for k in ("cartilage_bone", "soft_core", "soft_extended")]
    axes[1].legend(handles=handles, frameon=False, fontsize=6.5,
                   loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=3)
    fig.tight_layout()
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    fig.savefig(OUT_FIG)
    plt.close(fig)
    print("wrote", OUT_FIG)
    return True


if __name__ == "__main__":
    fig2()
