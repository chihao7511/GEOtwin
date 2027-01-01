#!/usr/bin/env python
"""gu96: C4 post-readout diagnostics (report only, written after the primary readout). usage: P"""
import sys, json, sqlite3, numpy as np, pandas as pd
from scipy.stats import wilcoxon
P = sys.argv[1]; c = sqlite3.connect(f"{P}/tool/geotwin.sqlite"); cache = {}
def S(a):
    if a not in cache: cache[a] = {g: h for g, h in c.execute("SELECT sg.gsm, fp.h FROM sg JOIN fp ON fp.gsm=sg.gsm WHERE sg.gse=?", (a,))}
    return cache[a]
E = {json.loads(l)["pmid"]: json.loads(l) for l in open(f"{P}/results/c4_extract.jsonl")}; R = pd.read_csv(f"{P}/results/c4_series_metrics.tsv", sep="\t", dtype={"pmid": str}); D = pd.read_csv(f"{P}/results/c4_paper_d.tsv", sep="\t", dtype={"pmid": str})
rows = []
for p in D.pmid:
    T = [a for a in E[p]["training_series"] if S(a)]; tg = set(); th = set()
    for a in T: tg |= set(S(a)); th |= set(S(a).values())
    O = R[(R.pmid == p) & (R.cls == "overlap")].series.unique(); same = hid = n = 0
    for a in O:
        s = S(a); n += len(s); same += sum(g in tg for g in s); hid += sum((g not in tg) and (h in th) for g, h in s.items())
    rows.append({"pmid": p, "same_gsm": same / n, "hidden": hid / n, "n_train": len(T), "conf": E[p].get("confidence")})
D = D.merge(pd.DataFrame(rows), on="pmid"); D["kind"] = np.where(D.same_gsm < .1, "hidden only (different accession)", np.where(D.hidden < .1, "same accession only", "both")); D.to_csv(f"{P}/results/c4_paper_d_annot.tsv", sep="\t", index=False)
def rd(A, lab):
    if len(A) < 3: print(lab, "papers", len(A), "mean d", round(float(A.d.mean()), 4) if len(A) else None); return
    rng = np.random.default_rng(20261229); b = [A.d.values[rng.integers(0, len(A), len(A))].mean() for _ in range(5000)]
    print(f"{lab}: papers {len(A)}; mean d {A.d.mean():+.4f} [{np.percentile(b, 2.5):+.4f}, {np.percentile(b, 97.5):+.4f}]; median {A.d.median():+.4f}; positive {(A.d > 0).sum()} negative {(A.d < 0).sum()}")
print("Wilcoxon signed-rank p (all 48):", round(float(wilcoxon(D.d).pvalue), 4)); v = np.sort(D.d.values); print("10% trimmed mean:", round(float(v[5:-5].mean()), 4))
for k, A in D.groupby("kind"): rd(A, k)
rd(D[D.conf != "low"], "extraction confidence high/medium"); rd(D[D.conf == "high"], "extraction confidence high")
rd(D[D.nkeys >= 2], ">=2 paired metrics"); print("overlap-type counts", D.kind.value_counts().to_dict())
Rk = R[R.pmid.isin(D.pmid)]; print("contributing series: overlap", Rk[Rk.cls == "overlap"].drop_duplicates(["pmid", "series"]).shape[0], "clean", Rk[Rk.cls == "clean"].drop_duplicates(["pmid", "series"]).shape[0])
print("most frequent overlapping validation series:", Rk[Rk.cls == "overlap"].drop_duplicates(["pmid", "series"]).series.value_counts().head(8).to_dict())
