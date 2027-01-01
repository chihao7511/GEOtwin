#!/usr/bin/env python
"""gu80: value fingerprints from series matrix files (first 3000 data rows, 30 blocks of 100). resumable. usage: P LIST OUT NCONN"""
import sys, re, json, zlib, time, hashlib, threading, requests
from concurrent.futures import ThreadPoolExecutor
P, LIST, OUT, W = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); UA = {"User-Agent": "research-client/1.0"}; NR, BL = 3000, 100; lock = threading.Lock()
def H(s): return hashlib.blake2b(s.encode(), digest_size=8).hexdigest()
def val(x):
    x = x.strip().strip('"')
    try: return f"{float(x):.3f}"
    except Exception: return "NA"
def stream(u):
    r = requests.get(u, headers=UA, stream=True, timeout=120); r.raise_for_status(); d = zlib.decompressobj(31); buf = b""
    for ch in r.iter_content(1 << 16):
        buf += d.decompress(ch)
        while True:
            i = buf.find(b"\n")
            if i < 0: break
            yield buf[:i].decode("utf8", "replace").rstrip("\r"); buf = buf[i + 1:]
    r.close()
def one_file(g, u, fn):
    gsm = None; gpl = None; rows = []; intab = False; it = stream(u)
    try:
        for l in it:
            if not intab:
                if l.startswith("!Sample_platform_id"): gpl = l.split("\t")[1].strip('"')
                elif l.startswith("!series_matrix_table_begin"): intab = True
                continue
            if gsm is None: gsm = [x.strip('"') for x in l.split("\t")[1:]]; continue
            if l.startswith("!series_matrix_table_end"): break
            q = l.split("\t"); rows.append((q[0].strip('"'), q[1:]))
            if len(rows) >= NR: break
    finally: it.close()
    if not gsm: return {"gse": g, "file": fn, "err": "no table"}
    blocks = []
    for b in range(0, len(rows) - BL + 1, BL):
        R = rows[b:b + BL]; key = H("|".join(r[0] for r in R)); hs = []
        for j in range(len(gsm)):
            v = [val(r[1][j]) if j < len(r[1]) else "NA" for r in R]; hs.append(H("|".join(v)) if len(set(v)) >= 30 else None)
        blocks.append([key, hs])
    return {"gse": g, "file": fn, "gpl": gpl, "gsm": gsm, "nrow": len(rows), "blocks": blocks}
def one(g):
    out = []
    try:
        b = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/"; r = None
        for k in range(5):
            try:
                r = requests.get(b, headers=UA, timeout=60)
                if r.status_code in (200, 404): break
            except Exception: pass
            time.sleep(3 * (k + 1))
        if r is None or r.status_code != 200: return [{"gse": g, "file": g, "err": f"dir {getattr(r, 'status_code', 'x')}"}]
        for x in sorted(set(re.findall(r'href="([^"/]+_series_matrix\.txt\.gz)"', r.text))):
            for k in range(4):
                try: out.append(one_file(g, b + x, x[:-len("_series_matrix.txt.gz")])); break
                except Exception as e:
                    if k == 3: out.append({"gse": g, "file": x, "err": repr(e)[:100]})
                    time.sleep(4 * (k + 1))
    except Exception as e: out.append({"gse": g, "file": g, "err": repr(e)[:100]})
    return out
S = [l.strip() for l in open(LIST) if l.strip()]; done = set()
try:
    for l in open(OUT):
        x = json.loads(l)
        if "err" not in x or x["err"].startswith("dir 404") or x["err"] == "no table": done.add(x["gse"])
except FileNotFoundError: pass
todo = [g for g in S if g not in done]; print("series", len(S), "todo", len(todo), flush=True); n = 0; t0 = time.time()
with open(OUT, "a") as f, ThreadPoolExecutor(W) as ex:
    for res in ex.map(one, todo):
        with lock:
            for x in res: f.write(json.dumps(x) + "\n")
            f.flush(); n += 1
            if n % 200 == 0: print(n, len(todo), round(n / (time.time() - t0), 2), "/s", flush=True)
print("MATFP_DONE", n, flush=True)
