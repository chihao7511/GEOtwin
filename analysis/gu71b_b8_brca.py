#!/usr/bin/env python
"""gu71b B8 add-on: n43 ten-gene breast formula on GSE17705 (validation set III), duplicated (also in GSE6532/GSE4922 GPL96) vs new arrays. report only."""
import sys, json, gzip, re, numpy as np, pandas as pd
P = sys.argv[1]; fp = dict(l.rstrip("\n").split("\t")[:2] for l in open(f"{P}/data/fp_map.tsv"))
def rd(f):
    p = [x.strip() for x in open(f"{P}/data/mat/{f}.probe")]; g = [x.strip() for x in open(f"{P}/data/mat/{f}.gsm")]; return pd.DataFrame(np.fromfile(f"{P}/data/mat/{f}.bin", "<f4").reshape(len(g), len(p)).T, index=p, columns=g)
A = {}; t = False
for l in gzip.open(f"{P}/data/gpl/GPL96.annot.gz", "rt", errors="replace"):
    if l.startswith("!platform_table_begin"): t = True; continue
    q = l.split("\t")
    if t and len(q) > 2 and q[2]:
        for s in q[2].split("///"): A.setdefault(s, []).append(q[0])
tr = set(); meta = {}
for l in open(f"{P}/data/hdr_full.jsonl"):
    h = json.loads(l)
    if h["gse"] in ("GSE6532", "GSE4922"):
        acc = [v for k, v in h["sam"] if k == "geo_accession"][0]; pl = [v for k, v in h["sam"] if k == "platform_id"][0]; tr |= {fp[g] for g, p in zip(acc, pl) if p == "GPL96" and g in fp}
    if h["gse"] == "GSE17705":
        acc = [v for k, v in h["sam"] if k == "geo_accession"][0]
        for k, v in h["sam"]:
            if k.startswith("characteristics"):
                for g, x in zip(acc, v):
                    m = re.match(r"(distant relapse|event time|profiling lab)[^:]*:\s*(.*)", x)
                    if m: meta.setdefault(g, {})[m.group(1)] = m.group(2)
X = rd("GSE17705"); w = {"CCNE1": 0.24, "CITED2": 0.19, "DDX54": 0.32, "EGFR": 0.16, "MDM2": 0.26, "MED1": 0.23, "SFRP1": -0.47, "CASP9": -0.23, "FOXH1": -0.26, "UBA5": -0.22}; s = 0; miss = []
for g, c in w.items():
    pr = [p for p in A.get(g, []) if p in X.index]
    if not pr: miss.append(g); continue
    v = X.loc[pr].mean(0); s = s + c * (v - v.mean()) / v.std()
def cidx(s, t, e):
    num = den = 0.0
    for i in np.where(e == 1)[0]:
        m = t > t[i]; den += m.sum(); num += (s[i] > s[m]).sum() + .5 * (s[i] == s[m]).sum()
    return round(num / den, 3)
t = np.array([float(meta[g]["event time"]) for g in X.columns]); e = np.array([int(meta[g]["distant relapse"]) for g in X.columns]); dup = np.array([fp.get(g) in tr for g in X.columns]); lab = np.array([meta[g]["profiling lab"] for g in X.columns]); sv = s.values
print("missing genes", miss); print("all", len(t), int(e.sum()), cidx(sv, t, e)); print("duplicated in training series", int(dup.sum()), int(e[dup].sum()), cidx(sv[dup], t[dup], e[dup])); print("new", int((~dup).sum()), int(e[~dup].sum()), cidx(sv[~dup], t[~dup], e[~dup])); print(pd.crosstab(lab, dup))
rng = np.random.default_rng(20261225); d = []
for _ in range(2000):
    i = rng.choice(np.where(dup)[0], dup.sum()); j = rng.choice(np.where(~dup)[0], (~dup).sum()); d.append(cidx(sv[i], t[i], e[i]) - cidx(sv[j], t[j], e[j]))
print("dup - new bootstrap", np.round(np.percentile(d, [2.5, 50, 97.5]), 3))
