#!/usr/bin/env python
"""gu83 C2: does a declared relation on GEO reduce co-citation of twin series pairs? usage: P"""
import sys, json, collections, numpy as np, pandas as pd
P = sys.argv[1]; fl = {}; F = set()
for fn in ("a1_filelist.jsonl", "b4_filelist.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "cel" in x or x["gse"] not in fl: fl[x["gse"]] = x
for fn in ("a1_fp.jsonl", "b4_fp.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "h" in x and x["nu"] >= 50: F.add(x["gsm"])
M = {}
for l in open(f"{P}/data/b4_series_all.jsonl"): x = json.loads(l); M[x["gse"]] = x
I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
ev = set()
for a, x in fl.items():
    c = set(q[0] for q in x.get("cel", []))
    if c and len(c & F) >= .8 * len(c): ev.add(a)
def pm(a): return set(str(p) for p in ((M.get(a) or {}).get("pmids") or [])) | set(str(p) for p in ((I.get(a) or {}).get("pmids") or []))
g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED")][["ext", "acc"]].drop_duplicates(); g = g[g.acc.isin(ev)]
g = g[[p not in pm(a) for p, a in zip(g.ext, g.acc)]]; n = g.groupby("ext").acc.transform("size"); g = g[n >= 2]
cit = g.groupby("acc").ext.apply(set).to_dict(); print("evaluable", len(ev), "multi-series papers", g.ext.nunique())
T = pd.read_csv(f"{P}/results/b4c_twin_series_pairs.tsv", sep="\t"); D = pd.read_csv(f"{P}/results/b4_declared.tsv", sep="\t")[["g1", "g2", "hdr_ok", "declared", "gse_mention", "gsm_relation"]]
T = T.merge(D, on=["g1", "g2"], how="left"); print("pairs", len(T), "hdr ok", int((T.hdr_ok == True).sum())); T = T[T.hdr_ok == True]; rows = []
for r in T.itertuples():
    own = pm(r.g1) | pm(r.g2); a = cit.get(r.g1, set()) - own; b = cit.get(r.g2, set()) - own
    if len(a) < len(b): a, b = b, a
    rows.append({"g1": r.g1, "g2": r.g2, "ov": r.ov, "declared": bool(r.declared), "same_pmid": bool(r.same_pmid), "den": len(b), "num": len(a & b), "big": len(a)})
X = pd.DataFrame(rows); X.to_csv(f"{P}/results/c2_pairs.tsv", sep="\t", index=False); K = X[X.den >= 5].copy(); rng = np.random.default_rng(20261228)
def rd(K, lab):
    d, u = K[K.declared], K[~K.declared]; f = lambda z: z.num.sum() / z.den.sum(); bs = []
    if len(d) < 5 or len(u) < 5: print(lab, "too few", len(d), len(u)); return
    for _ in range(2000):
        dd = d.iloc[rng.integers(0, len(d), len(d))]; uu = u.iloc[rng.integers(0, len(u), len(u))]; bs.append(f(dd) / f(uu))
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"{lab}: declared pairs {len(d)} pooled {d.num.sum()}/{d.den.sum()}={f(d):.3f} (median per pair {(d.num/d.den).median():.3f}); undeclared pairs {len(u)} pooled {u.num.sum()}/{u.den.sum()}={f(u):.3f} (median {(u.num/u.den).median():.3f}); ratio {f(d)/f(u):.3f} [{lo:.3f}, {hi:.3f}]")
print("pairs with denominator >=5:", len(K), "of", len(X)); rd(K, "ALL (registered)"); rd(K[K.ov >= .5], "overlap>=0.5"); rd(K[K.ov < .5], "overlap<0.5"); rd(K[~K.same_pmid], "excluding same-publication pairs")
rd(K[K.den >= 20], "denominator>=20")
