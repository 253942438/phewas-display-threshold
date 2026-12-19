# -*- coding: utf-8 -*-
"""方向3 论文插图（matplotlib）"""
import csv
import glob
import math
import os
import random

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)
PANEL = os.path.join(r"E:\deepseek2\MR_骨靶点\方向2_预检数据", "endpoint_effects_full.tsv")
NULLDIR = os.path.join(HERE, "dir3", "nullpanel")
POS_NULL = 51360817
COLS = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp",
        "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"]

COL = {"cartilage_bone": "#2b6cb0", "soft_core": "#dd6b20", "soft_extended": "#f6ad55"}
LAB = {"cartilage_bone": "Cartilage / bone (n=21)",
       "soft_core": "Soft tissue, core (n=43)",
       "soft_extended": "Soft tissue, extended (n=15)"}

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.8, "savefig.dpi": 400})


# ---------------- Figure 1 ----------------
def fig1():
    names = ["rs4252548\nIL11 R112H", "rs143383\nGDF5", "rs173497\nNR3C1 eQTL", "rs7412\nAPOE e2"]
    shown = [135, 261, 124, 249]
    total = 2470
    masked = [total - s for s in shown]
    fig, ax = plt.subplots(figsize=(6.5, 2.6))
    y = range(len(names))
    ax.barh(y, shown, color="#c53030", label="Statistics displayed")
    ax.barh(y, masked, left=shown, color="#e2e8f0", label="Statistics masked (p > 0.05)")
    for i, s in enumerate(shown):
        ax.text(s + 40, i, "%.1f%%" % (100 * s / total), va="center", fontsize=8)
    ax.set_yticks(list(y))
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xlabel("FinnGen R12 endpoints (n = 2,470)")
    ax.set_xlim(0, total)
    ax.invert_yaxis()
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=2, fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "Fig1_api_audit.png"))
    plt.close(fig)


# ---------------- data for Fig 2 ----------------
def load_panel():
    rows = {}
    with open(PANEL, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                r["or"] = float(r["or"]); r["ci_low"] = float(r["ci_low"])
                r["ci_high"] = float(r["ci_high"]); r["p"] = float(r["p"])
                r["fdr"] = float(r["fdr"]) if r["fdr"] not in ("", "NA") else None
            except (ValueError, KeyError):
                continue
            rows[r["phenocode"]] = r
    return rows


def load_null(panel):
    out = []
    for path in glob.glob(os.path.join(NULLDIR, "*.tsv")):
        ep = os.path.basename(path)[:-4]
        rec = None
        for line in open(path, encoding="utf-8", errors="replace"):
            f_ = line.rstrip("\n").split("\t")
            if len(f_) < 11:
                continue
            try:
                if int(f_[1]) == POS_NULL:
                    rec = dict(zip(COLS, f_)); break
            except ValueError:
                continue
        if rec is None or ep not in panel:
            continue
        b, se = float(rec["beta"]), float(rec["sebeta"])
        out.append(dict(phenocode=ep, cls=panel[ep]["class"],
                        phenotype=panel[ep]["phenotype"],
                        or_=math.exp(b), lo=math.exp(b - 1.96 * se),
                        hi=math.exp(b + 1.96 * se),
                        p=float(rec["pval"])))
    return out


def fig2(panel, nullrows):
    idx = [dict(r, or_=r["or"], lo=r["ci_low"], hi=r["ci_high"], cls=r["class"]) for r in panel.values()]
    order = {"cartilage_bone": 0, "soft_core": 1, "soft_extended": 2}
    idx.sort(key=lambda r: (order[r["cls"]], r["or_"]))
    nullrows.sort(key=lambda r: (order[r["cls"]], r["or_"]))

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 6.2), sharex=True)
    for ax, rows, title, show_fdr in [
            (axes[0], idx, "A  Index variant (rs4252548)", True),
            (axes[1], nullrows, "B  Negative control (rs2470187)", False)]:
        for i, r in enumerate(rows):
            c = COL[r["cls"]]
            ax.plot([r["lo"], r["hi"]], [i, i], color=c, lw=0.9, solid_capstyle="butt")
            sig = (r["fdr"] is not None and r["fdr"] < 0.05) if show_fdr else (r["p"] < 0.05)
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
    fig.savefig(os.path.join(FIG, "Fig2_forest.png"))
    plt.close(fig)


# ---------------- Figure 3 ----------------
def fig3(panel):
    soft = [r for r in panel.values() if r["class"].startswith("soft")]
    sgn = [1 if r["or"] > 1 else -1 for r in soft]
    random.seed(20261217)
    draws = []
    for _ in range(50000):
        s = random.sample(sgn, 7)
        d = sum(1 for x in s if x == s[0])
        draws.append(max(d, 7 - d))  # 较大的一侧
    from collections import Counter
    cnt = Counter(draws)
    ks = [4, 5, 6, 7]
    vals = [cnt.get(k, 0) / len(draws) for k in ks]

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax = axes[0]
    bars = ax.bar([str(k) for k in ks], vals, color=["#cbd5e0", "#a0aec0", "#e53e3e", "#742a2a"])
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.005, "%.3f" % v, ha="center", fontsize=7)
    ax.set_xlabel("Concordant directions among 7 randomly drawn\nsoft-tissue endpoints")
    ax.set_ylabel("Proportion of 50,000 draws")
    ax.set_ylim(0, max(vals) * 1.25)
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    ns = list(range(10, 81))
    p6 = 0.108
    exp_n = [math.comb(n, 7) * p6 for n in ns]
    ax.plot(ns, exp_n, color="#2b6cb0", lw=1.4)
    ax.set_yscale("log")
    ax.axvline(58, color="0.5", ls="--", lw=0.8)
    ax.text(59, max(exp_n) * 0.25, "58 soft-tissue\nendpoints", fontsize=6.5, color="0.35")
    ax.set_xlabel("Panel size (n endpoints)")
    ax.set_ylabel("Expected number of coherent\n7-endpoint subsets (log scale)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "Fig3_coherence.png"))
    plt.close(fig)
    print("P(>=6 same direction) =", vals[2] + vals[3])


if __name__ == "__main__":
    panel = load_panel()
    nullrows = load_null(panel)
    print("panel:", len(panel), "null rows:", len(nullrows))
    fig1()
    fig2(panel, nullrows)
    fig3(panel)
    print("figures ->", FIG)
