#!/usr/bin/env python
"""gu68 B4 gate G-b: full-array comparison for 60 newly sampled fingerprint-identical pairs. usage: P"""
import sys, zlib, time, re, struct, numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
P = sys.argv[1]; T = pd.read_csv(f"{P}/results/b4_gb_pairs.tsv", sep="\t")
exec(open(f"{P}/scripts/gu65_cel_full.py").read().split("def full(b):")[1].split("rng = np.random")[0].join(["def full(b):", ""]))
def get(g, f):
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{g[:-3]}nnn/{g}/suppl/{requests.utils.quote(f)}"
    for k in range(8):
        try:
            r = requests.get(u, headers={"User-Agent": "research-client/1.0"}, timeout=180)
            if r.status_code == 200: return full(zlib.decompress(r.content, 31) if r.content[:2] == b"\x1f\x8b" else r.content)
        except Exception as e: last = e
        time.sleep(3 + 3 * k)
    return None
def one(r):
    try:
        x = get(r.a, r.fa); y = get(r.b, r.fb)
        if x is None or y is None: return {"a": r.a, "b": r.b, "err": "download"}
        if x[:2] != y[:2]: return {"a": r.a, "b": r.b, "n": len(x[2]), "same": 0.0, "err": "dim"}
        return {"a": r.a, "b": r.b, "n": len(x[2]), "same": float(np.mean(np.round(x[2], 1) == np.round(y[2], 1))), "err": ""}
    except Exception as e: return {"a": r.a, "b": r.b, "err": repr(e)[:100]}
with ThreadPoolExecutor(4) as ex: O = pd.DataFrame(list(ex.map(one, T.itertuples())))
O.to_csv(f"{P}/results/b4_gb.tsv", sep="\t", index=False); ok = O[O.err == ""]; print("compared", len(ok), "same>=0.999:", int((ok.same >= .999).sum()), "failed", int((O.err != "").sum())); print(O[(O.err != "") | (O.same < .999)].to_string()); print("GB2_DONE")
