#!/usr/bin/env python
"""gu65 B6: full CEL download for 12 pre-specified pairs, uniform log2 + quantile normalisation, 20,000 random cells. usage: P NCONN"""
import sys, os, re, json, zlib, struct, time, numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
P, NCONN = sys.argv[1], int(sys.argv[2]); D = f"{P}/data/celfull"; os.makedirs(D, exist_ok=True)
Z = pd.read_csv(f"{P}/results/u4b_h2h.tsv", sep="\t"); Z = Z[(Z.cls == "pos") & (Z.medcor_twin < 0.99)].copy(); Z["tot"] = Z.n1 + Z.n2; Z = Z.sort_values(["tot", "g1", "g2"]).head(12).reset_index(drop=True)
Z[["g1", "g2", "f1", "f2", "gpl", "n1", "n2", "twins", "medcor_twin"]].to_csv(f"{P}/results/b6_pairs.tsv", sep="\t", index=False); print(Z[["g1", "g2", "f1", "f2", "n1", "n2", "twins"]].to_string(), flush=True)
cel = {}
for fn in ("a1_filelist.jsonl", "b4_filelist.jsonl"):
    if os.path.exists(f"{P}/data/{fn}"):
        for l in open(f"{P}/data/{fn}"):
            for g, f, z in json.loads(l).get("cel", []): cel.setdefault(g, (f, z))
def gs(f): return [x.strip() for x in open(f"{P}/data/mat/{f}.gsm")]
need = sorted({g for _, r in Z.iterrows() for g in gs(r.f1) + gs(r.f2) if g in cel}); print("CEL needed", len(need), "GB", round(sum(cel[g][1] for g in need) / 1e9, 1), flush=True)
S = requests.Session(); S.headers["User-Agent"] = "research-client/1.0"
def dl(g):
    o = f"{D}/{g}.cel.gz"
    if os.path.exists(o) and os.path.getsize(o) == cel[g][1]: return 1
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{g[:-3]}nnn/{g}/suppl/{requests.utils.quote(cel[g][0])}"
    for k in range(8):
        try:
            r = requests.get(u, headers={"User-Agent": "research-client/1.0"}, timeout=120)
            if r.status_code == 200 and len(r.content) == cel[g][1]: open(o + ".part", "wb").write(r.content); os.replace(o + ".part", o); return 1
        except Exception: pass
        time.sleep(3 + 3 * k)
    return 0
with ThreadPoolExecutor(NCONN) as ex: ok = list(ex.map(dl, need))
print("downloaded", sum(ok), "of", len(need), flush=True)
def full(b):
    if b[:5] == b"[CEL]":
        i = b.find(b"[INTENSITY]"); h = b[:i].decode("latin1"); c = int(re.search(r"Cols=(\d+)", h).group(1)); r = int(re.search(r"Rows=(\d+)", h).group(1)); j = b.find(b"\n", b.find(b"CellHeader", i)) + 1; e = b.find(b"[", j); t = np.loadtxt(b[j:e if e > 0 else None].decode("latin1").splitlines(), usecols=(0, 1, 2), ndmin=2); v = np.zeros(c * r, np.float32); v[(t[:, 0] + t[:, 1] * c).astype(int)] = t[:, 2]; return c, r, v
    if struct.unpack("<i", b[:4])[0] == 64:
        c, r, n, hl = struct.unpack("<4i", b[8:24]); o = 24 + hl
        for _ in range(2): l = struct.unpack("<i", b[o:o + 4])[0]; o += 4 + l
        o += 16; a = np.frombuffer(b[o:o + 10 * c * r], dtype=np.dtype([("m", "<f4"), ("s", "<f4"), ("n", "<i2")])); return c, r, a["m"].astype(np.float32)
    if b[0] == 59:
        g = struct.unpack(">I", b[6:10])[0]; hd = b[:g]
        def par(name):
            k = name.encode("utf-16-be"); i = hd.find(k); return struct.unpack(">I", hd[i + len(k) + 4:i + len(k) + 8])[0]
        c, r = par("affymetrix-cel-cols"), par("affymetrix-cel-rows"); ds = struct.unpack(">I", b[g + 4:g + 8])[0]; da = struct.unpack(">I", b[ds:ds + 4])[0]; return c, r, np.frombuffer(b[da:da + 4 * c * r], dtype=">f4").astype(np.float32)
    raise ValueError("fmt")
rng = np.random.default_rng(20261225)
for i, r in Z.iterrows():
    try:
        G = [g for g in dict.fromkeys(gs(r.f1) + gs(r.f2)) if os.path.exists(f"{D}/{g}.cel.gz")]; A = []; keep = []; dim = None
        for g in G:
            try: c, rr, v = full(zlib.decompress(open(f"{D}/{g}.cel.gz", "rb").read(), 31))
            except Exception as e: print("parse fail", g, repr(e)[:60], flush=True); continue
            if dim is None: dim = (c, rr)
            if (c, rr) != dim or len(v) != c * rr: print("dim mismatch", g, c, rr, dim, flush=True); continue
            A.append(np.log2(np.maximum(v, 1.0))); keep.append(g)
        A = np.vstack(A); ref = np.sort(A, axis=1).mean(0); idx = rng.choice(A.shape[1], 20000, replace=False); out = np.empty((A.shape[0], 20000), np.float32)
        for k in range(A.shape[0]): rk = np.argsort(np.argsort(A[k], kind="stable"), kind="stable"); out[k] = ref[rk[idx]]
        s1 = set(gs(r.f1)); s2 = set(gs(r.f2))
        for tag, ss in (("1", s1), ("2", s2)):
            m = [k for k, g in enumerate(keep) if g in ss]; b = f"{P}/data/mat/U{i}_{tag}"; out[m].astype("<f4").tofile(b + ".bin"); open(b + ".probe", "w").write("\n".join(f"c{x}" for x in idx) + "\n"); open(b + ".gsm", "w").write("\n".join(keep[k] for k in m) + "\n")
        print("pair", i, r.g1, r.g2, "arrays", len(keep), "of", len(G), "dim", dim, flush=True)
    except Exception as e: print("pair", i, "ERR", repr(e)[:200], flush=True)
print("CELFULL_DONE")
