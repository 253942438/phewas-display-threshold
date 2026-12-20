# -*- coding: utf-8 -*-
"""58 · R13 持久性核查：同一条展示规则在 FinnGen R13 是否仍然存在

对 R12 审计用过的四个变异，查 r13.finngen.fi 的同一接口，统计
端点总数、有估计值的数量、可见 p 的最大值。
输出：results/r13_api_audit.csv（成功才写）
用法：python scripts/58_r13_persistence.py
"""
import csv
import json
import os
import ssl
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "r13_api_audit.csv")
VARIANTS = [
    ("rs4252548", "19-55368304-C-T"),
    ("rs143383", "20-35438203-G-A"),
    ("rs173497", "5-143123495-A-G"),
    ("rs7412", "19-44908822-C-T"),
]
BASE = "https://r13.finngen.fi/api/variant/"
UA = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}
CTX = ssl.create_default_context()


def probe(vid):
    url = BASE + vid
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=60, context=CTX) as r:
        return json.loads(r.read().decode())


def main():
    rows = []
    for rsid, vid in VARIANTS:
        try:
            d = probe(vid)
        except Exception as e:
            print(f"{rsid:10} {vid:22} 失败: {e}")
            continue
        # PheWeb 的 variant 接口把结果放在 results 里
        recs = d.get("results") or d.get("data") or []
        if isinstance(recs, dict):
            recs = list(recs.values())
        n = len(recs)
        shown = [x for x in recs if x.get("pval") is not None]
        ps = [float(x["pval"]) for x in shown]
        rows.append({
            "rsid": rsid, "variant_id": vid, "n_total": n,
            "n_shown": len(shown), "pct_shown": round(100 * len(shown) / n, 2) if n else "",
            "p_max_shown": max(ps) if ps else "",
            "p_min_shown": min(ps) if ps else "",
        })
        print(f"{rsid:10} {vid:22} total={n:5d} shown={len(shown):4d} "
              f"({100*len(shown)/n:4.1f}%)  p_max={max(ps) if ps else 'NA'}")

    if rows:
        with open(OUT, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print("wrote", OUT)
    else:
        print("无可写结果")


if __name__ == "__main__":
    main()
