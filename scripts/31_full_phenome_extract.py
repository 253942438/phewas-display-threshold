# -*- coding: utf-8 -*-
"""
全表型组提取：rs143383（chr20:35,438,203 G/A）在 FinnGen R12 全部 2,469 个终点的效应。
多线程 + tabix 区域提取 + 断点续跑。
输出：dir3/full_phenome/rs143383_phenome.tsv（endpoint, pos, ref, alt, beta, se, p, found）
"""
import gzip
import http.client
import json
import os
import struct
import sys
import threading
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(HERE, "dir3", "full_phenome")
CACHE = os.path.join(OUTDIR, "_tbi")
os.makedirs(CACHE, exist_ok=True)
OUT = os.path.join(OUTDIR, "rs143383_phenome.tsv")

BUCKET = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
CHR, POS = 20, 35438203
START, END = POS - 50000, POS + 50000
SKIP = {0, 37450}
CHUNK = 8_000_000
THREADS = 8

_lock = threading.Lock()
_tbi_lock = threading.Lock()


def fetch_range(url, start, end, retries=6):
    buf, cur = bytearray(), start
    while cur <= end:
        stop = min(cur + CHUNK - 1, end)
        moved = False
        for attempt in range(retries):
            try:
                req = urllib.request.Request(url, headers={"Range": "bytes=%d-%d" % (cur, stop)})
                with urllib.request.urlopen(req, timeout=120) as r:
                    data = r.read()
                if data:
                    buf.extend(data); cur += len(data); moved = True
                break
            except http.client.IncompleteRead as e:
                if e.partial:
                    buf.extend(e.partial); cur += len(e.partial); moved = True
                break
            except Exception:
                time.sleep(0.8 + 0.4 * attempt)
        if not moved:
            raise RuntimeError("stalled at %d" % cur)
    return bytes(buf)


def decompress_lenient(blob):
    out, data = [], blob
    while data:
        d = zlib.decompressobj(31)
        try:
            out.append(d.decompress(data) + d.flush())
        except zlib.error:
            break
        if not d.eof:
            break
        data = d.unused_data
    return b"".join(out)


def bins_in_region(beg, end):
    lo, hi = beg >> 14, (end - 1) >> 14
    fine = {4681 + i for i in range(lo, hi + 1)}
    out = set(fine)
    for b in fine:
        while b > 0:
            out.add(b)
            b = (b - 1) >> 3
    return out - SKIP


def load_bins(endpoint):
    cache = os.path.join(CACHE, endpoint + ".tbi")
    if not os.path.exists(cache):
        u = BUCKET + endpoint + ".gz.tbi"
        req = urllib.request.Request(u, method="HEAD")
        size = int(urllib.request.urlopen(req, timeout=60).headers["Content-Length"])
        blob = fetch_range(u, 0, size - 1)
        with _tbi_lock:
            tmp = cache + ".tmp"
            open(tmp, "wb").write(blob)
            os.replace(tmp, cache)
    tbi = gzip.decompress(open(cache, "rb").read())
    n_ref, fmt, cs, cb, ce, meta, skip, l_nm = struct.unpack("<8i", tbi[4:36])
    p = 36
    names = [x.decode() for x in tbi[p:p + l_nm].split(b"\x00") if x]
    p += l_nm
    refs = []
    for _ in range(n_ref):
        n_bin, = struct.unpack("<i", tbi[p:p + 4]); p += 4
        bins = {}
        for _ in range(n_bin):
            bid, nc = struct.unpack("<Ii", tbi[p:p + 8]); p += 8
            ch = []
            for _ in range(nc):
                a, b = struct.unpack("<QQ", tbi[p:p + 16]); p += 16
                ch.append((a, b))
            bins[bid] = ch
        n_intv, = struct.unpack("<i", tbi[p:p + 4]); p += 4
        p += 8 * n_intv
        refs.append(bins)
    return names, refs


def extract_one(endpoint):
    full = "finngen_R12_" + endpoint
    names, refs = load_bins(full)
    ri = next(i for i, n in enumerate(names) if n in (str(CHR), "chr" + str(CHR)))
    bins = refs[ri]
    want = [c for b in bins_in_region(START, END) if b in bins for c in bins[b]]
    if not want:
        return endpoint, None
    sb = min(a for a, _ in want) >> 16
    eb = (max(b for _, b in want) >> 16) + 2 * 65536
    blob = fetch_range(BUCKET + full + ".gz", sb, eb - 1)
    text = decompress_lenient(blob).decode("utf-8", errors="replace")
    for line in text.split("\n"):
        f_ = line.split("\t")
        if len(f_) < 10:
            continue
        try:
            if int(f_[1]) == POS:
                return endpoint, (f_[2], f_[3], f_[8], f_[9], f_[6], f_[4])
        except ValueError:
            continue
    return endpoint, None


def main():
    done = set()
    if os.path.exists(OUT):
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
    print("total=%d done=%d todo=%d threads=%d" % (len(eps), len(done), len(todo), THREADS), flush=True)

    mode = "a" if done else "w"
    fout = open(OUT, mode, encoding="utf-8")
    if mode == "w":
        fout.write("endpoint\tref\talt\tbeta\tse\tp\trsid\n")
        fout.flush()

    t0 = time.time()
    n_done = 0
    with ThreadPoolExecutor(max_workers=THREADS) as ex:
        futs = {ex.submit(extract_one, e): e for e in todo}
        for fut in as_completed(futs):
            ep = futs[fut]
            try:
                ep, rec = fut.result()
            except Exception as e:
                print("FAIL", ep, repr(e)[:80], flush=True)
                continue
            if rec is None:
                line = "%s\tNA\tNA\tNA\tNA\tNA\tNA\n" % ep
            else:
                ref, alt, beta, se, p, rs = rec
                line = "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (ep, ref, alt, beta, se, p, rs)
            with _lock:
                fout.write(line)
                fout.flush()
            n_done += 1
            if n_done % 100 == 0:
                el = time.time() - t0
                print("  %d/%d  %.0fs  (%.1f/s, ETA %.0f min)" % (
                    n_done, len(todo), el, n_done / el, (len(todo) - n_done) / max(n_done / el, 1e-6) / 60), flush=True)
    fout.close()
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
