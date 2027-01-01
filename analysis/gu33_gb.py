#!/usr/bin/env python
"""gu33: G-b. up to 60 cross-series twins (one per series pair), full CEL download, all-cell comparison."""
import sys, json, zlib, struct, re, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
P = sys.argv[1]; sys.path.insert(0, f"{P}/scripts"); import gu31_cel as m
T = pd.read_csv(f"{P}/results/a1_twin_series_pairs.tsv", sep="\t"); T = T.drop_duplicates(["ex1", "ex2"]); T = T.sample(min(60, len(T)), random_state=1); fn = {}
for l in open(f"{P}/data/a1_fp.jsonl"): x = json.loads(l); fn[x["gsm"]] = x["f"]
def full(g):
    b = m.get(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{g[:-3]}nnn/{g}/suppl/{m.requests.utils.quote(fn[g])}"); b = zlib.decompress(b, 31) if b[:2] == b"\x1f\x8b" else b; _, c, r, _, _ = m.parse(b); m_nc = m.NC
    n = c * r
    if b[:5] == b"[CEL]":
        i = b.find(b"[INTENSITY]"); L = b[i:].decode("latin1").splitlines()[1:]; v = []
        for x in L:
            p = x.split()
            if len(p) >= 4 and p[0].isdigit(): v.append(float(p[2]))
            elif x.startswith("[") and v: break
        return np.round(np.array(v[:n]), 1)
    if struct.unpack("<i", b[:4])[0] == 64:
        o = 24 + struct.unpack("<i", b[20:24])[0]
        for _ in range(2): o += 4 + struct.unpack("<i", b[o:o + 4])[0]
        o += 16; return np.round(np.frombuffer(b[o:o + 10 * n], dtype=np.dtype([("m", "<f4"), ("s", "<f4"), ("n", "<i2")]))["m"].astype(float), 1)
    g0 = struct.unpack(">I", b[6:10])[0]; o = g0 + 4; ds = struct.unpack(">I", b[o:o + 4])[0]; da = struct.unpack(">I", b[ds:ds + 4])[0]; return np.round(np.frombuffer(b[da:da + 4 * n], dtype=">f4").astype(float), 1)
def one(r):
    try: a, b = full(r.ex1), full(r.ex2); return {"g1": r.g1, "g2": r.g2, "a": r.ex1, "b": r.ex2, "n": len(a), "same": float((a == b).mean()) if len(a) == len(b) else 0.0}
    except Exception as e: return {"g1": r.g1, "g2": r.g2, "a": r.ex1, "b": r.ex2, "err": repr(e)[:100]}
with ThreadPoolExecutor(8) as ex: R = pd.DataFrame(list(ex.map(one, list(T.itertuples()))))
R.to_csv(f"{P}/results/a1_gb.tsv", sep="\t", index=False); ok = R[R.same.notna()]; print(len(R), "compared", len(ok), "same>=0.999:", int((ok.same >= .999).sum()), "rate", (ok.same >= .999).mean()); print(ok[ok.same < .999].to_string()); print("GB_DONE")
