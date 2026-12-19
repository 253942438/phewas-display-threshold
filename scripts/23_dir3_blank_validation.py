# -*- coding: utf-8 -*-
"""
方向3 的关键验证：FinnGen API 置空的终点，其真实 p 值是否都 >0.05？
做法：取 rs143383（chr20:35438203 G/A）的 API 返回，
      随机抽 12 个"统计量被置空"的终点，回到原始 sumstats 提取真实 p。
"""
import importlib.util
import json
import os
import random
import ssl
import urllib.request

ROOT = r"E:\deepseek2\MR_骨靶点"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "dir3")
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location("fx", os.path.join(ROOT, "_finngen_extract.py"))
fx = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fx)

UA = {"User-Agent": "Mozilla/5.0", "Accept": "application/json"}
CTX = ssl.create_default_context()
POS, CHR = 35438203, 20


def api(variant):
    req = urllib.request.Request("https://r12.finngen.fi/api/variant/" + variant, headers=UA)
    return json.loads(urllib.request.urlopen(req, timeout=120, context=CTX).read().decode())


d = api("20-35438203-G-A")
res = d["results"]
blank = [r for r in res if r.get("pval") in (None, "NA")]
ok = [r for r in res if r.get("pval") not in (None, "NA")]
print("API: 总终点 %d，有统计量 %d，置空 %d" % (len(res), len(ok), len(blank)))
pv = sorted(float(r["pval"]) for r in ok)
print("有统计量的 p 范围: %.3g ~ %.3g" % (pv[0], pv[-1]))

random.seed(7)
sample = random.sample(blank, 12)
rows = []
for r in sample:
    ep = r["phenocode"]
    try:
        recs = fx.extract(ep, CHR, POS - 40000, POS + 40000)
    except Exception as e:
        print("%-30s EXTRACT_FAIL %s" % (ep, repr(e)[:80]))
        continue
    hit = None
    for line in recs:
        f = line.split("\t")
        if len(f) > 9 and f[1] == str(POS):
            hit = f
            break
    if not hit:
        print("%-30s SNP_NOT_IN_FILE" % ep)
        rows.append((ep, "NOT_TESTED", "", "", ""))
        continue
    p = float(hit[6])
    rows.append((ep, "ok", hit[8], hit[9], "%.4g" % p))
    print("%-30s beta=%-10s se=%-10s p=%.4g   %s" % (ep, hit[8], hit[9], p, "PASS(>0.05)" if p > 0.05 else "FAIL(<=0.05)"))

with open(os.path.join(OUT, "blank_validation.tsv"), "w", encoding="utf-8") as f:
    f.write("phenocode\tstatus\tbeta\tse\tp\n")
    for r in rows:
        f.write("\t".join(r) + "\n")
print("saved ->", os.path.join(OUT, "blank_validation.tsv"))
