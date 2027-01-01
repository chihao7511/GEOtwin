#!/usr/bin/env python
"""gu10: per-GSE eligible sample sets (human+mouse ARCHS4) and twinned GSE pairs (exact; near D<=0.006 human). No paper-side data touched."""
import sys, re, json, pickle, itertools, collections, numpy as np, pandas as pd, h5py
P, OLD, A4 = sys.argv[1], sys.argv[2], sys.argv[3]
gse_samples = collections.defaultdict(set); exact = collections.Counter(); near = collections.Counter(); samp_ser = {}
for sp in ["human", "mouse"]:
    f = h5py.File(f"{A4}/{sp}_gene_v2.latest.h5", "r"); s = f["meta/samples"]; z = np.load(f"{OLD}/data/fp_{sp}.npz")
    elig = np.where((s["singlecellprobability"][:] < .5) & (z["nnz"] >= 1000))[0]
    if sp == "human": assert np.array_equal(elig, np.load(f"{OLD}/data/elig_human.npy"))
    ser = np.array([x.decode() for x in s["series_id"][:]])[elig]; gsm = np.array([x.decode() for x in s["geo_accession"][:]])[elig]; h = z["h"][elig]
    ss = [frozenset(x.split(",")) for x in ser]
    for k, st in enumerate(ss):
        for g in st: gse_samples[g].add((sp, k))
    df = pd.DataFrame({"h": h, "k": np.arange(len(h))}); df["n"] = df.groupby("h").h.transform("size"); t = df[df.n > 1]
    for _, g in t.groupby("h"):
        idx = g.k.to_numpy()
        for i, j in itertools.combinations(idx, 2):
            if ss[i] & ss[j]: continue          # same-series twins (快测口径: within)
            for a in ss[i]:
                for b in ss[j]:
                    if a != b: exact[tuple(sorted((a, b)))] += 1
    print(sp, "eligible", len(elig), "twin samples", len(t), flush=True)
    if sp == "human":
        nc = pd.read_parquet(f"{OLD}/results/near_candidates_human.parquet"); print(nc.dtypes.to_string(), len(nc), flush=True)
        json.dump({c: str(nc[c].dtype) for c in nc.columns}, open(f"{P}/results/near_cols.json", "w"))
        pickle.dump({"ss": ss, "gsm": gsm}, open(f"{P}/data/human_ss.pkl", "wb"))
        NC = nc
# near twins: columns discovered at runtime
c = {x.lower(): x for x in NC.columns}; ci, cj, cd = c.get("i"), c.get("j"), c.get("d")
ev = NC[c["evaluable"]] if "evaluable" in c else (NC[c["g"]] >= 200 if "g" in c else True)
nn = NC[(NC[cd] <= 0.006) & ev]; hs = pickle.load(open(f"{P}/data/human_ss.pkl", "rb"))["ss"]; nnear = 0
for i, j in zip(nn[ci].to_numpy(), nn[cj].to_numpy()):
    if hs[i] & hs[j]: continue
    nnear += 1
    for a in hs[i]:
        for b in hs[j]:
            if a != b: near[tuple(sorted((a, b)))] += 1
print("near cross-series sample pairs D<=0.006", nnear, flush=True)
sz = {g: len(v) for g, v in gse_samples.items()}
valid = lambda a, b: not (gse_samples[a] <= gse_samples[b] or gse_samples[b] <= gse_samples[a])
rows = []
for k in set(exact) | set(near):
    a, b = k
    if not valid(a, b): continue
    rows.append({"g1": a, "g2": b, "n_exact": exact.get(k, 0), "n_near": near.get(k, 0), "size1": sz[a], "size2": sz[b]})
T = pd.DataFrame(rows); T["overlap"] = (T[["n_exact", "n_near"]].max(1) / T[["size1", "size2"]].min(1)).clip(upper=1); T.to_csv(f"{P}/results/twinned_gse_pairs.tsv", sep="\t", index=False)
pickle.dump({g: v for g, v in gse_samples.items()}, open(f"{P}/data/gse_samples.pkl", "wb"))
print("eligible GSE", len(sz), "twinned GSE pairs (valid)", len(T), "exact", int((T.n_exact > 0).sum()), "near-only", int((T.n_exact == 0).sum()), "GSEs involved", len(set(T.g1) | set(T.g2)), flush=True); print("TABLES_DONE")
