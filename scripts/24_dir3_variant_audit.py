# -*- coding: utf-8 -*-
"""方向3：多变异 API 截断审计——每个变异返回多少终点、多少被置空"""
import json
import ssl
import time
import urllib.request

UA = {"User-Agent": "Mozilla/5.0", "Accept": "application/json"}
CTX = ssl.create_default_context()

RSIDS = ["rs4252548", "rs143383", "rs3846662", "rs553741", "rs4441215",
         "rs2899472", "rs173497", "rs12916", "rs11591147", "rs7412"]


def ensembl(rs):
    u = "https://rest.ensembl.org/variation/human/%s?content-type=application/json" % rs
    req = urllib.request.Request(u, headers=UA)
    d = json.loads(urllib.request.urlopen(req, timeout=60, context=CTX).read().decode())
    for m in d.get("mappings", []):
        if m.get("assembly_name") == "GRCh38":
            alleles = m["allele_string"].split("/")
            if len(alleles) == 2:
                return m["seq_region_name"], m["start"], alleles[0], alleles[1]
    return None


def api(vid):
    u = "https://r12.finngen.fi/api/variant/" + vid
    req = urllib.request.Request(u, headers=UA)
    return json.loads(urllib.request.urlopen(req, timeout=120, context=CTX).read().decode())


rows = []
for rs in RSIDS:
    try:
        info = ensembl(rs)
        if not info:
            print(rs, "no GRCh38 mapping"); continue
        chrom, pos, ref, alt = info
        vid = "%s-%s-%s-%s" % (chrom, pos, ref, alt)
        d = api(vid)
        res = d["results"]
        shown = [r for r in res if r.get("pval") not in (None, "NA")]
        blanks = len(res) - len(shown)
        pv = sorted(float(r["pval"]) for r in shown)
        rows.append((rs, vid, len(res), len(shown), blanks, "%.1f%%" % (100.0 * len(shown) / len(res)),
                     "%.2g" % pv[0], "%.3g" % pv[-1]))
        print("%-12s %-24s total=%-5d shown=%-4d blank=%-5d (%.1f%%)  p: %.2g..%.3g" % (
            rs, vid, len(res), len(shown), blanks, 100.0 * len(shown) / len(res), pv[0], pv[-1]))
    except Exception as e:
        print(rs, "ERR", repr(e)[:100])
    time.sleep(0.4)

import os
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dir3", "variant_audit.tsv")
os.makedirs(os.path.dirname(out), exist_ok=True)
with open(out, "w", encoding="utf-8") as f:
    f.write("rsid\tvariant_id\tn_total\tn_shown\tn_blank\tpct_shown\tp_min\tp_max_shown\n")
    for r in rows:
        f.write("\t".join(str(x) for x in r) + "\n")
print("saved ->", out)
