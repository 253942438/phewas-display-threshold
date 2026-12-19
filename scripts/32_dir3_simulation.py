# -*- coding: utf-8 -*-
"""
两阶段选择的假阳性率模拟：
  阶段1 只保留 p<0.05 的终点（浏览器行为）
  阶段2 在可见终点里按"组织类"分组，挑出同向最一致的一组，声称组织特异性

在全局零假设下，量化这个流程的"有效一类错误率"，并考察
  n_endpoints（面板大小）、class 数、类内 k、终点间相关 ρ 的影响。

输出：dir3/sim_results.tsv、figures/Fig4_simulation.png
"""
import itertools
import json
import math
import os
import random
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "dir3")
FIG = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIG, exist_ok=True)


def simulate(n_ep, n_class, rho, reps=4000, seed=1):
    """返回：可见终点数、'至少一个类出现 >=k 同向' 的概率（k=3..6）"""
    rng = random.Random(seed)
    hits = {k: 0 for k in (3, 4, 5, 6)}
    visible_n = []
    for _ in range(reps):
        g = rng.gauss(0, 1)
        z = []
        for _i in range(n_ep):
            e = rng.gauss(0, 1)
            z.append(math.sqrt(rho) * g + math.sqrt(1 - rho) * e)
        vis = [(i, z[i]) for i in range(n_ep) if abs(z[i]) > 1.96]
        visible_n.append(len(vis))
        if not vis:
            continue
        # 随机分配组织类
        cls = {i: rng.randrange(n_class) for i, _ in vis}
        for k in (3, 4, 5, 6):
            found = False
            for c in range(n_class):
                vals = [v for i, v in vis if cls[i] == c]
                n = len(vals)
                if n < k:
                    continue
                pos = sum(1 for v in vals if v > 0)
                if pos >= k or (n - pos) >= k:
                    found = True
                    break
            if found:
                hits[k] += 1
    total_vis = sum(visible_n) / len(visible_n)
    return total_vis, {k: hits[k] / reps for k in hits}


def main():
    scenarios = []
    for n_ep in (79, 500, 2470):
        for n_class in (2, 3, 5):
            for rho in (0.0, 0.2, 0.5):
                scenarios.append((n_ep, n_class, rho))

    rows = []
    for n_ep, n_class, rho in scenarios:
        vis, probs = simulate(n_ep, n_class, rho)
        rows.append(dict(n_ep=n_ep, n_class=n_class, rho=rho, visible=round(vis, 1),
                         **{"p_k%d" % k: round(probs[k], 4) for k in probs}))
        print("n=%4d classes=%d rho=%.1f visible=%6.1f  P(>=3)=%.3f P(>=4)=%.3f P(>=5)=%.3f P(>=6)=%.3f" % (
            n_ep, n_class, rho, vis, probs[3], probs[4], probs[5], probs[6]), flush=True)

    with open(os.path.join(OUT, "sim_results.tsv"), "w", encoding="utf-8") as f:
        f.write("n_endpoints\tn_classes\trho\tmean_visible\tP_ge3\tP_ge4\tP_ge5\tP_ge6\n")
        for r in rows:
            f.write("%d\t%d\t%.1f\t%.1f\t%.4f\t%.4f\t%.4f\t%.4f\n" % (
                r["n_ep"], r["n_class"], r["rho"], r["visible"],
                r["p_k3"], r["p_k4"], r["p_k5"], r["p_k6"]))

    # 图：固定 classes=3，看 n 与 rho 的影响（k=4）
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    for ax, k, ttl in [(axes[0], 4, "≥4 concordant endpoints"), (axes[1], 5, "≥5 concordant endpoints")]:
        for n_ep, marker in [(79, "o"), (500, "s"), (2470, "^")]:
            ys = [r["p_k%d" % k] for r in rows if r["n_ep"] == n_ep and r["n_class"] == 3]
            xs = [r["rho"] for r in rows if r["n_ep"] == n_ep and r["n_class"] == 3]
            ax.plot(xs, ys, marker=marker, label="n = %d" % n_ep, lw=1.2)
        ax.axhline(0.05, color="0.4", ls="--", lw=0.8)
        ax.set_xlabel("Correlation among endpoints (ρ)")
        ax.set_ylabel("Probability of declaring a\n'tissue-specific' signal")
        ax.set_title(ttl, fontsize=8, loc="left")
        ax.set_xticks([0.0, 0.2, 0.5])
        ax.set_yscale("log")
        ax.set_ylim(0.002, 1.2)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "Fig4_simulation.png"), dpi=400)
    print("saved", os.path.join(FIG, "Fig4_simulation.png"))


if __name__ == "__main__":
    main()
