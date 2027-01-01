#!/usr/bin/env python
"""gu85: supplementary file lists of the non-CEL array series (all per-sample files). resumable. usage: P LIST OUT NCONN"""
import sys, re, json, time, requests
from concurrent.futures import ThreadPoolExecutor
P, LIST, OUT, W = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); UA = {"User-Agent": "research-client/1.0"}
def one(a):
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/suppl/filelist.txt"; last = None
    for k in range(6):
        try:
            r = requests.get(u, headers=UA, timeout=40)
            if r.status_code == 404: return {"gse": a, "err": "404"}
            if r.status_code == 200:
                F = [x.split("\t") for x in r.content.decode("latin1").splitlines() if x.startswith("File\t")]; out = []
                for x in F:
                    m = re.match(r"(GSM\d+)", x[1], re.I)
                    if m and len(x) > 3: out.append([m.group(1).upper(), x[1], int(x[3]) if x[3].isdigit() else -1])
                return {"gse": a, "files": out, "nfile": len(F)}
            last = r.status_code
        except Exception as e: last = type(e).__name__
        time.sleep(3 * (k + 1))
    return {"gse": a, "err": f"fail {last}"}
S = [l.strip() for l in open(LIST) if l.strip()]; done = set()
try:
    for l in open(OUT):
        x = json.loads(l)
        if "files" in x or x.get("err") == "404": done.add(x["gse"])
except FileNotFoundError: pass
todo = [a for a in S if a not in done]; print("todo", len(todo), flush=True)
with open(OUT, "a") as f, ThreadPoolExecutor(W) as ex:
    for i, x in enumerate(ex.map(one, todo)):
        f.write(json.dumps(x) + "\n"); f.flush()
        if i % 300 == 0: print(i, flush=True)
print("FLIST_DONE", flush=True)
