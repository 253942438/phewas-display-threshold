# -*- coding: utf-8 -*-
"""56 · 补充嵌套证据：M13 家族里的骨关节病定义 + 父子病例包含关系

输出：results/nesting_osteoarthritis.csv、results/nesting_pairs.csv
用法：python scripts/56_nesting_oa_details.py
"""
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MANIFEST = r"E:\deepseek2\MR_骨靶点\方向1_药物靶点骨科安全\raw\fg_manifest_R12.tsv"
NEST = os.path.join(ROOT, "results", "endpoint_nesting.csv")
OUT_OA = os.path.join(ROOT, "results", "nesting_osteoarthritis.csv")
OUT_PAIRS = os.path.join(ROOT, "results", "nesting_pairs.csv")

OA = re.compile(r"ARTHROSIS|OSTEOARTHR|COXARTHROS|GONARTHROS", re.I)


def main():
    with open(MANIFEST, encoding="utf-8", errors="replace") as fh:
        man = {r["phenocode"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(NEST, encoding="utf-8") as fh:
        nest = {r["phenocode"]: r for r in csv.DictReader(fh)}   # endpoint_nesting.csv 是逗号分隔

    # 1) M13 家族中的骨关节病定义
    oa = []
    for code, r in man.items():
        if OA.search(code):
            try:
                ncase = int(float(r["num_cases"]))
            except (ValueError, TypeError):
                ncase = None
            oa.append({
                "phenocode": code,
                "phenotype": r["phenotype"],
                "num_cases": ncase,
                "parent": nest[code]["parent"],
            })
    oa.sort(key=lambda x: -(x["num_cases"] or 0))
    with open(OUT_OA, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["phenocode", "phenotype", "num_cases", "parent"],
                           lineterminator="\n")
        w.writeheader()
        w.writerows(oa)
    total_oa = sum(x["num_cases"] for x in oa if x["num_cases"])
    print(f"M13 内骨关节病定义: {len(oa)} 个，病例数合计 {total_oa:,}（同一批病例被重复计入）")
    for x in oa[:8]:
        print("  %-38s %8s cases  parent=%s" % (x["phenocode"], f"{x['num_cases']:,}" if x['num_cases'] else "NA", x["parent"] or "-"))

    # 2) 父子对的病例包含关系
    pairs = []
    for code, r in nest.items():
        p = r["parent"]
        if not p:
            continue
        try:
            cc = int(float(man[code]["num_cases"]))
            pc = int(float(man[p]["num_cases"]))
        except (ValueError, TypeError, KeyError):
            continue
        pairs.append({
            "parent": p, "child": code,
            "parent_cases": pc, "child_cases": cc,
            "child_over_parent": round(cc / pc, 3) if pc else "",
            "child_within_parent": "yes" if cc <= pc else "no",
        })
    with open(OUT_PAIRS, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pairs[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(pairs)
    within = sum(1 for x in pairs if x["child_within_parent"] == "yes")
    ratios = sorted(x["child_over_parent"] for x in pairs if x["child_over_parent"] != "")
    print(f"\n父子对: {len(pairs)} 个；子集病例 <= 父级病例的有 {within} 个")
    if ratios:
        print(f"  子/父病例比中位数 {ratios[len(ratios)//2]:.2f}，范围 {ratios[0]:.2f}–{ratios[-1]:.2f}")
    print("wrote", OUT_OA)
    print("wrote", OUT_PAIRS)


if __name__ == "__main__":
    main()
