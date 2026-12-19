# -*- coding: utf-8 -*-
"""方向3：阴性对照变异 rs2470187（chr15:51,360,817 C/T, MAF 2.4%）的 79 终点全量提取"""
import csv
import importlib.util
import os
import time

ROOT = r"E:\deepseek2\MR_骨靶点"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "dir3", "nullpanel")
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location("fx", os.path.join(ROOT, "_finngen_extract.py"))
fx = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fx)

PANEL = os.path.join(ROOT, "方向2_预检数据", "endpoint_effects_full.tsv")
POS, CHR = 51360817, 15

eps = []
with open(PANEL, encoding="utf-8", errors="replace") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        eps.append(r["phenocode"])
print("panel endpoints:", len(eps), flush=True)

for i, ep in enumerate(eps, 1):
    dst = os.path.join(OUT, ep + ".tsv")
    if os.path.exists(dst) and os.path.getsize(dst) > 50:
        continue
    t0 = time.time()
    try:
        rows = fx.extract(ep, CHR, POS - 50000, POS + 50000)
    except Exception as e:
        print("[FAIL] %s %s" % (ep, repr(e)[:100]), flush=True)
        continue
    open(dst, "w", encoding="utf-8").write("\n".join(rows))
    print("[%3d/%3d] %-40s rows=%d %.1fs" % (i, len(eps), ep, len(rows), time.time() - t0), flush=True)
print("DONE", flush=True)
