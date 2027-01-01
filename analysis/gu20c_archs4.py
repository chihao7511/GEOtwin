#!/usr/bin/env python
"""gu20c: does the metadata key agree with count-level twins in ARCHS4 human? Report only."""
import sys, json, itertools, numpy as np, pandas as pd, h5py
P, OLD, A4 = sys.argv[1:4]; E = pd.read_parquet(f"{P}/data/ena_experiments.parquet", filters=[("gsm", ">", 0)]).drop_duplicates("gsm").set_index("gsm")
s = h5py.File(f"{A4}/human_gene_v2.latest.h5", "r")["meta/samples"]; el = np.load(f"{OLD}/data/elig_human.npy"); dec = lambda k: np.array([x.decode() for x in s[k][:]])[el]
A = pd.DataFrame({"gs": dec("geo_accession"), "ser": dec("series_id"), "h": np.load(f"{OLD}/data/fp_human.npz")["h"][el]}); A["gsm"] = A.gs.str[3:].astype(np.int64); A = A.join(E[["tax", "paired", "reads", "bases", "study"]], on="gsm"); A["ok"] = A.reads.notna(); res = {"archs4_eligible": len(A), "in_ena": int(A.ok.sum())}
A["n"] = A.groupby("h").h.transform("size"); n = hit = miss = 0
for _, g in A[A.n > 1].groupby("h"):
    r = list(g[["ser", "ok", "reads", "bases"]].itertuples(index=False, name=None))[:40]
    for a, b in itertools.combinations(r, 2):
        if set(a[0].split(",")) & set(b[0].split(",")): continue
        if not (a[1] and b[1]): miss += 1; continue
        n += 1; hit += a[2] == b[2] and a[3] == b[3]
res["recall"] = {"exact_cross_series_pairs": n, "same_key": int(hit), "recall": round(hit / max(n, 1), 4), "unmapped": miss}
nc = pd.read_parquet(f"{OLD}/results/near_candidates_human.parquet", columns=["gsm1", "gsm2", "D", "G"]); nc = nc[(nc.D <= .006) & (nc.G >= 200)]; near = set(tuple(sorted(x)) for x in zip(nc.gsm1, nc.gsm2))
K = A[A.ok & (A.reads >= 1_000_000)].copy(); kc = ["tax", "paired", "reads", "bases"]; K["kn"] = K.groupby(kc).h.transform("size"); pn = same = nr = 0
for _, g in K[K.kn > 1].groupby(kc):
    r = list(g[["gs", "h", "study"]].itertuples(index=False, name=None))[:40]
    for a, b in itertools.combinations(r, 2):
        if a[2] == b[2]: continue
        pn += 1; same += a[1] == b[1]; nr += a[1] != b[1] and tuple(sorted((a[0], b[0]))) in near
res["precision"] = {"key_pairs_cross_study": pn, "identical_counts": int(same), "near": int(nr), "precision": round((same + nr) / max(pn, 1), 4)}; json.dump(res, open(f"{P}/results/u1c_archs4.json", "w"), indent=1); print(json.dumps(res, indent=1)); print("U1C_DONE", flush=True)
