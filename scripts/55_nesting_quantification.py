# -*- coding: utf-8 -*-
"""55 · 量化 FinnGen 终点的嵌套结构

目的（回应"你的 2,464 个检验不独立"）：用端点编码的层级关系，给出
  · 有多少端点是另一终点的严格父级（前缀）
  · 最深嵌套层数、最大子树规模
  · 顶层家族（首个词根）的数量与规模
输出：results/endpoint_nesting.csv（逐端点）、results/nesting_summary.csv（汇总）

数据：方向1_药物靶点骨科安全/raw/fg_manifest_R12.tsv（2,469 个 manifest 端点）
用法：python scripts/55_nesting_quantification.py
"""
import csv
import os
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MANIFEST = r"E:\deepseek2\MR_骨靶点\方向1_药物靶点骨科安全\raw\fg_manifest_R12.tsv"
OUT_EP = os.path.join(ROOT, "results", "endpoint_nesting.csv")
OUT_SUM = os.path.join(ROOT, "results", "nesting_summary.csv")


def main():
    with open(MANIFEST, encoding="utf-8", errors="replace") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    codes = {r["phenocode"]: r for r in rows}
    allcodes = set(codes)
    print("manifest endpoints:", len(rows))

    # 1) 严格前缀父级（按 '_' 切分的真前缀）
    def parent_of(code):
        parts = code.split("_")
        for k in range(len(parts) - 1, 0, -1):
            cand = "_".join(parts[:k])
            if cand in allcodes and cand != code:
                return cand
        return None

    parent = {c: parent_of(c) for c in allcodes}
    children = defaultdict(list)
    for c, p in parent.items():
        if p:
            children[p].append(c)

    def depth(c):
        d, cur = 0, c
        while parent.get(cur):
            cur = parent[cur]
            d += 1
            if d > 20:
                break
        return d

    depth_of = {c: depth(c) for c in allcodes}

    def subtree_size(c):
        """包含自身的子树规模（沿 children 递归）。"""
        seen, stack = 1, [c]
        while stack:
            cur = stack.pop()
            for ch in children.get(cur, []):
                seen += 1
                stack.append(ch)
        return seen

    roots = [c for c in allcodes if not parent.get(c)]
    # 每个端点归属的根
    def root_of(c):
        cur = c
        while parent.get(cur):
            cur = parent[cur]
        return cur

    root_map = {c: root_of(c) for c in allcodes}
    root_sizes = Counter(root_map.values())

    # 2) 首个词根（不含 '_' 的前缀部分）作为粗家族
    lead = {}
    for c in allcodes:
        # 有的编码是 "AB1TUBERCU_MILIARY"，有的是 "M13_ARTHROSIS"：取 '_' 前，若无 '_' 取前 3 字符
        lead[c] = c.split("_")[0] if "_" in c else c[:3]
    lead_sizes = Counter(lead.values())

    # 写逐端点表
    out_rows = [{
        "phenocode": c,
        "phenotype": codes[c]["phenotype"],
        "category": codes[c]["category"][:60],
        "parent": parent[c] or "",
        "depth": depth_of[c],
        "root": root_map[c],
        "subtree_size": subtree_size(c),
        "lead_family": lead[c],
    } for c in sorted(allcodes)]
    with open(OUT_EP, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)

    summary = [
        {"metric": "endpoints_total", "value": len(allcodes)},
        {"metric": "endpoints_with_parent", "value": sum(1 for c in allcodes if parent[c])},
        {"metric": "endpoints_with_children", "value": sum(1 for c in allcodes if children.get(c))},
        {"metric": "max_depth", "value": max(depth_of.values())},
        {"metric": "roots_nested_trees", "value": len(roots)},
        {"metric": "roots_with_children", "value": sum(1 for c in roots if children.get(c))},
        {"metric": "largest_subtree", "value": max(subtree_size(c) for c in allcodes)},
        {"metric": "largest_root_family", "value": root_sizes.most_common(1)[0][1]},
        {"metric": "largest_lead_family", "value": lead_sizes.most_common(1)[0][1]},
        {"metric": "n_lead_families", "value": len(lead_sizes)},
    ]
    with open(OUT_SUM, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["metric", "value"], lineterminator="\n")
        w.writeheader()
        w.writerows(summary)

    print("\n--- summary ---")
    for s in summary:
        print("  %-24s %s" % (s["metric"], s["value"]))
    print("\n--- 最深链条示例 ---")
    deepest = sorted(allcodes, key=lambda c: -depth_of[c])[:3]
    for c in deepest:
        chain, cur = [], c
        while cur:
            chain.append(cur)
            cur = parent[cur]
        print("  " + " > ".join(reversed(chain)))
    print("\n--- 最大子树（按根） ---")
    for root, n in root_sizes.most_common(3):
        print("  %-28s %d" % (root, n))
    print("\n--- 最大的 5 个首词家族 ---")
    for fam, n in lead_sizes.most_common(5):
        print("  %-12s %d" % (fam, n))
    print("\nwrote", OUT_EP)
    print("wrote", OUT_SUM)


if __name__ == "__main__":
    main()
