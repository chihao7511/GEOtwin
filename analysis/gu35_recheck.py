#!/usr/bin/env python
"""gu35: independent A1 recompute (pandas joins, no shared code with gu32)."""
import sys, json, pandas as pd
P = sys.argv[1]
fp = pd.read_json(f"{P}/data/a1_fp.jsonl", lines=True, dtype={"h": str}); fp = fp[fp.h.notna() & (fp.nu >= 50)].drop_duplicates("gsm", keep="last")
L = []
for l in open(f"{P}/data/a1_filelist.jsonl"):
    x = json.loads(l)
    for q in x.get("cel", []): L.append((x["gse"], q[0]))
M = pd.DataFrame(L, columns=["gse", "gsm"]).drop_duplicates(); M["ok"] = M.gsm.isin(fp.gsm)
ok = M.groupby("gse").ok.mean(); ev = set(ok.index[ok >= .8]); X = M[M.ok & M.gse.isin(ev)].merge(fp[["gsm", "h"]], on="gsm"); n = X.groupby("gse").size()
sh = X.merge(X, on="gsm"); sh = sh[sh.gse_x < sh.gse_y].groupby(["gse_x", "gse_y"]).size()
nested = {k for k, v in sh.items() if v >= min(n[k[0]], n[k[1]])}
sib = {(a, b) for a, b in sh.index}
Y = X.merge(X, on="h"); Y = Y[(Y.gse_x < Y.gse_y) & (Y.gsm_x != Y.gsm_y)]
gs = X.groupby("gsm").gse.agg(set); Y["both"] = [bool(gs[a] & gs[b]) for a, b in zip(Y.gsm_x, Y.gsm_y)]; Y = Y[~Y.both]
tw = {k for k in Y.groupby(["gse_x", "gse_y"]).size().index} - nested
C = pd.read_csv(f"{P}/data/a1_cites.tsv", sep="\t", dtype=str).drop_duplicates(); C = C[C.acc.isin(ev)]
Q = C.merge(C, on="ext"); Q = Q[Q.acc_x < Q.acc_y]; k = list(zip(Q.acc_x, Q.acc_y)); Q["nest"] = [z in nested for z in k]; Q["tw"] = [z in tw for z in k]
Q = Q[~Q.nest]; r = Q.groupby("ext").tw.any()
mc = Y.groupby(["gse_x", "gse_y"]).agg(a=("gsm_x", "nunique"), b=("gsm_y", "nunique")); 
one = {k for k, v in mc.iterrows() if min(v.a, v.b) == 1}; Q["tw2"] = [z in tw and z not in one for z in zip(Q.acc_x, Q.acc_y)]
print("evaluable", len(ev), "twin series pairs", len(tw), "single-sample pairs", len(one & tw)); print("A1", int(r.sum()), len(r), r.mean()); r2 = Q.groupby("ext").tw2.any(); print("A1 requiring >=2 duplicated samples", int(r2.sum()), r2.mean())
print("series involved", len({x for z in tw for x in z}), "of", len(ev)); print("RECHECK_DONE")
