# -*- coding: utf-8 -*-
"""63 · 其他 PheWeb 部署是否也屏蔽 p>0.05 的统计量（v2：适配 phenos 键）

PheWeb 标准 /api/variant/ 返回 {"phenos":[{pval,beta,...}, ...]}；
若某部署把不显著项的 pval/beta 置空，则 n_with_pval < n_endpoints。
输出：results/other_pheweb_audit.csv
用法：python scripts/63_other_pheweb_probe.py
"""
import csv
import json
import os
import ssl
import time
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "other_pheweb_audit.csv")

INSTANCES = [
    ("UKB-TOPMed", "https://pheweb.org/UKB-TOPMed/api/variant/"),
    ("UKB-SAIGE", "https://pheweb.org/UKB-SAIGE/api/variant/"),
    ("UKB-Neale", "https://pheweb.org/UKB-Neale/api/variant/"),
    ("MGI-BioVU", "https://pheweb.org/MGI-BioVU/api/variant/"),
    ("FinMetSeq", "http://pheweb.sph.umich.edu/FinMetSeq/api/variant/"),
]
VARIANTS = [
    ("rs7412_GRCh37", "19-45412079-C-T"),
    ("rs7412_GRCh38", "19-44908822-C-T"),
    ("rs429358_GRCh37", "19-45411941-T-C"),
    ("rs429358_GRCh38", "19-44908684-T-C"),
]
UA = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}
CTX = ssl.create_default_context()
CTX.check_hostname = False
CTX.verify_mode = ssl.CERT_NONE


def fetch(url, tries=3):
    last = None
    for _ in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60, context=CTX) as r:
                raw = r.read().decode()
            return json.loads(raw)
        except urllib.error.HTTPError as e:
            last = f"HTTP {e.code}"
            if e.code == 404:
                return "404"
            time.sleep(2)
        except Exception as e:
            last = type(e).__name__
            time.sleep(2)
    return last


def main():
    rows = []
    for name, base in INSTANCES:
        for label, vid in VARIANTS:
            d = fetch(base + vid)
            if d == "404":
                continue
            if not isinstance(d, dict):
                print(f"{name:12} {label:18} 不可用: {d}")
                continue
            recs = d.get("phenos") or d.get("results") or []
            if not recs:
                continue
            n = len(recs)
            with_p = sum(1 for x in recs if x.get("pval") is not None)
            with_beta = sum(1 for x in recs if x.get("beta") is not None)
            rows.append({
                "instance": name, "variant_label": label, "variant_id": vid,
                "n_endpoints": n, "n_with_pval": with_p, "n_with_beta": with_beta,
                "pct_with_pval": round(100 * with_p / n, 1) if n else "",
                "max_pval": max((x["pval"] for x in recs if x.get("pval") is not None), default=""),
            })
            print(f"{name:12} {label:18} endpoints={n:5d} with_pval={with_p:5d} "
                  f"({100*with_p/n:5.1f}%) with_beta={with_beta:5d} max_p={rows[-1]['max_pval']}")
            break

    if rows:
        with open(OUT, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print("wrote", OUT)


if __name__ == "__main__":
    main()
