#!/usr/bin/env python
"""gu13: independent recomputation of U3 (table joins, no shared code with gu12) + funnel of the denominator."""
import sys, json, pickle, itertools, pandas as pd
P = sys.argv[1]
g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]
print("rows", len(g), "src", g.src.value_counts().head(5).to_dict())
g["acc"] = g.acc.str.strip().str.upper(); print("prefix", g.acc.str[:3].value_counts().head(5).to_dict())
g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED")][["ext", "acc"]].drop_duplicates()
info = pd.DataFrame([json.loads(l) for l in open(f"{P}/data/gse_info.jsonl")]).drop_duplicates("gse").set_index("gse")
GS = pickle.load(open(f"{P}/data/gse_samples.pkl", "rb"))
own = info.pmids.explode().dropna(); ownset = set(zip(own, own.index))
g["own"] = [t in ownset for t in zip(g.ext, g.acc)]; g["elig"] = g.acc.isin(GS.keys())
g["type"] = g.acc.map(info["type"]).fillna("NA"); g["seqrna"] = g.type.str.contains("Expression profiling by high throughput"); g["noinfo"] = ~g.acc.isin(info.index)
n = lambda x, k=2: int((x.groupby("ext").size() >= k).sum()); t = g[~g.own]
print({"papers": g.ext.nunique(), "gse>=2": n(g), "third>=1": n(t, 1), "third>=2": n(t), "third seqRNA>=2": n(t[t.seqrna]), "third eligible>=2": n(t[t.elig]), "seqrna cites": int(t.seqrna.sum()), "eligible among them": int((t.seqrna & t.elig).sum()), "own cites": int(g.own.sum()), "noinfo": int(g.noinfo.sum())})
r = t[t.elig]; r = r[r.groupby("ext").acc.transform("size") >= 2]
T = pd.read_csv(f"{P}/results/twinned_gse_pairs.tsv", sep="\t"); tw = set(zip(T.g1, T.g2)); inv = set(T.g1) | set(T.g2)
val = set(str(json.loads(l)["pmid"]) for l in open(f"{P}/data/epmc_validation_genre.jsonl"))
D = N = Dv = Nv = Ex = Exv = 0
for p, L in r.groupby("ext").acc.apply(sorted).items():
    s = set(L); v = p in val
    if not any(not (GS[a] <= GS[b] or GS[b] <= GS[a]) for a, b in itertools.combinations(L, 2)): continue
    hit = any(q in tw for q in itertools.combinations(L, 2)); e = bool(s & inv)
    D += 1; N += hit; Dv += v; Nv += v and hit; Ex += e; Exv += e and v
print({"D": D, "N": N, "rate": N / D, "Dv": Dv, "Nv": Nv, "rate_v": Nv / Dv, "exposed": Ex, "N/exposed": N / Ex, "exposed_v": Exv, "Nv/exposed_v": Nv / Exv}); print("RECHECK_DONE")
