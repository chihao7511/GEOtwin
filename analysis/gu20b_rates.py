#!/usr/bin/env python
"""gu20b: cross-study key matches, chance collisions from near-miss offsets (fixed-length), rates by strategy/year. Report only."""
import sys, json, numpy as np, pandas as pd
P = sys.argv[1]; E = pd.read_parquet(f"{P}/data/ena_experiments.parquet"); X = E[(E.reads >= 1_000_000) & (E.bases > 0)].copy(); kc = ["tax", "paired", "reads", "bases"]; print("eligible", len(X), flush=True)
u = X[kc + ["study"]].drop_duplicates(); ns = u.groupby(kc).size().rename("ns").reset_index(); X = X.merge(ns, on=kc, how="left"); X["dup"] = X.ns > 1; X["fixed"] = X.bases % X.reads == 0; X["L"] = np.where(X.fixed, X.bases // X.reads, -1)
def pairs(F, off):
    k = ["tax", "paired", "L"]; c = F.groupby(k + ["reads", "study"]).size().rename("c").reset_index(); t = c.groupby(k + ["reads"]).c.sum().rename("C").reset_index()
    if off == 0: return float(((t.C.astype(float) ** 2).sum() - (c.c.astype(float) ** 2).sum()) / 2)
    a = t.merge(t.assign(reads=t.reads - off).rename(columns={"C": "C2"}), on=k + ["reads"]); b = c.merge(c.assign(reads=c.reads - off).rename(columns={"c": "c2"}), on=k + ["reads", "study"]); return float((a.C.astype(float) * a.C2).sum() - (b.c.astype(float) * b.c2).sum())
res = {"all": {"eligible": len(X), "dup_cross_study": int(X.dup.sum()), "rate": float(X.dup.mean()), "Tb_dup": float(X.bases[X.dup].sum() / 1e12), "Tb_all": float(X.bases.sum() / 1e12)}}
def fdr(F, n): o = pairs(F, 0); m = [pairs(F, d) for d in range(1, n + 1)]; return {"exact_pairs": o, "chance_pairs_mean": float(np.mean(m)), "fdr": float(np.mean(m) / max(o, 1))}
F = X[X.fixed]; res["fixed_all"] = fdr(F, 10); print(json.dumps(res, indent=1), flush=True)
T = X.groupby("library_strategy", observed=True).agg(n=("dup", "size"), dup=("dup", "sum")).sort_values("n", ascending=False).reset_index(); T["rate"] = T.dup / T.n; T.to_csv(f"{P}/results/u1_by_strategy.tsv", sep="\t", index=False); print(T.head(12).to_string(index=False), flush=True)
Y = X.groupby("year").agg(n=("dup", "size"), dup=("dup", "sum")).reset_index(); Y["rate"] = Y.dup / Y.n; Y.to_csv(f"{P}/results/u1_by_year.tsv", sep="\t", index=False)
res["by_strategy_fdr"] = {s: fdr(F[F.library_strategy == s], 3) for s in T.library_strategy.head(6)}; print(json.dumps(res["by_strategy_fdr"], indent=1)); json.dump(res, open(f"{P}/results/u1b_rates.json", "w"), indent=1); print("U1B_DONE", flush=True)
