#!/usr/bin/env python
"""gu20b2: same quantities as gu20b, sort-based numpy. key=(tax,paired,reads,bases); near-miss offsets estimate chance collisions among fixed-length experiments."""
import sys, json, numpy as np, pandas as pd
P = sys.argv[1]; X = pd.read_parquet(f"{P}/data/ena_experiments.parquet", columns=["study", "tax", "paired", "reads", "bases", "library_strategy", "year"]); X = X[(X.reads >= 1_000_000) & (X.bases > 0)].reset_index(drop=True)
rd = X.reads.to_numpy(np.int64); bs = X.bases.to_numpy(np.int64); st = pd.factorize(X.study)[0].astype(np.uint64); g = (X.tax.to_numpy(np.int64) * 2 + X.paired.to_numpy(np.int64)); K = [np.uint64(k) for k in (0x9E3779B97F4A7C15, 0xC2B2AE3D27D4EB4F, 0x165667B19E3779F9, 0xD6E8FEB86659FD93)]
def mix(h): h = h ^ (h >> np.uint64(31)); h = h * K[1]; return h ^ (h >> np.uint64(29))
u = lambda a: a.astype(np.uint64)
key = mix(u(g) * K[0] + u(bs) * K[2]) + u(rd) * K[3]; uk = np.unique(np.stack([key, st], 1).view([("a", "<u8"), ("b", "<u8")]).ravel()); k1, c1 = np.unique(uk["a"], return_counts=True); multi = k1[c1 > 1]
p = np.clip(np.searchsorted(multi, key), 0, len(multi) - 1); dup = multi[p] == key; fixed = bs % rd == 0; L = np.where(fixed, bs // rd, 0); grp = mix(u(g) * K[0] + u(L) * K[2])
def cnt(m, off):
    base = grp[m] + u(rd[m]) * K[3]; o = np.uint64(off) * K[3]; s2 = mix(st[m] * K[0] + K[1])
    def cross(k):
        v, c = np.unique(k, return_counts=True); c = c.astype(float)
        return (v, c)
    v, c = cross(base); w, d = cross(base + s2)
    if off == 0: return ((c * c).sum() - (d * d).sum()) / 2
    def sh(v, c): q = v + o; i = np.clip(np.searchsorted(v, q), 0, len(v) - 1); h = v[i] == q; return (c[h] * c[i[h]]).sum()
    return sh(v, c) - sh(w, d)
def fdr(m, n): e = cnt(m, 0); x = [cnt(m, i) for i in range(1, n + 1)]; return {"exact_pairs": float(e), "chance_pairs": float(np.mean(x)), "share_by_chance": float(np.mean(x) / max(e, 1))}
res = {"eligible_experiments": len(X), "dup_cross_study": int(dup.sum()), "rate": float(dup.mean()), "Tb_dup": float(bs[dup].sum() / 1e12), "Tb_all": float(bs.astype(float).sum() / 1e12), "fixed_all": fdr(fixed, 5)}; print(json.dumps(res, indent=1), flush=True)
S = X.library_strategy.astype(str).to_numpy(); T = pd.DataFrame({"s": S, "dup": dup}).groupby("s").dup.agg(["size", "sum", "mean"]).sort_values("size", ascending=False); T.to_csv(f"{P}/results/u1_by_strategy.tsv", sep="\t"); pd.DataFrame({"y": X.year, "dup": dup}).groupby("y").dup.agg(["size", "sum", "mean"]).to_csv(f"{P}/results/u1_by_year.tsv", sep="\t"); print(T.head(10), flush=True)
res["by_strategy"] = {s: fdr(fixed & (S == s), 3) for s in T.index[:5]}; hr = fixed & (S == "RNA-Seq") & (X.tax.to_numpy() == 9606); res["human_rnaseq"] = fdr(hr, 5); print(json.dumps({k: res[k] for k in ["by_strategy", "human_rnaseq"]}, indent=1)); json.dump(res, open(f"{P}/results/u1b_rates.json", "w"), indent=1); print("U1B_DONE")
