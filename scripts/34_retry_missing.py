# -*- coding: utf-8 -*-
"""补跑全表型组提取中失败的终点（顺序执行 + 重试 + 限速）"""
import importlib.util
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "31_full_phenome_extract.py")
spec = importlib.util.spec_from_file_location("fx", SRC)
fx = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fx)

OUT = fx.OUT
done = set()
with open(OUT, encoding="utf-8") as f:
    next(f, None)
    for line in f:
        done.add(line.split("\t")[0])

man = os.path.join(HERE, "raw", "fg_manifest_R12.tsv")
eps = []
with open(man, encoding="utf-8", errors="replace") as f:
    head = f.readline().rstrip("\n").split("\t")
    idx = head.index("phenocode")
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) > idx:
            eps.append(parts[idx])

todo = [e for e in eps if e not in done]
print("missing:", len(todo), flush=True)

ok = fail = 0
with open(OUT, "a", encoding="utf-8") as fout:
    for i, ep in enumerate(todo, 1):
        rec = None
        for attempt in range(4):
            try:
                ep2, rec = fx.extract_one(ep)
                break
            except Exception as e:
                time.sleep(3 * (attempt + 1))
        if rec is None:
            line = "%s\tNA\tNA\tNA\tNA\tNA\tNA\n" % ep
            fail += 1
        else:
            ref, alt, beta, se, p, rs = rec
            line = "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (ep, ref, alt, beta, se, p, rs)
            ok += 1
        fout.write(line)
        fout.flush()
        if i % 10 == 0:
            print("  %d/%d ok=%d fail=%d" % (i, len(todo), ok, fail), flush=True)
        time.sleep(0.6)
print("DONE ok=%d fail=%d" % (ok, fail), flush=True)
