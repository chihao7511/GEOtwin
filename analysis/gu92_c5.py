#!/usr/bin/env python
"""gu92 C5: nominal vs unique sample size per paper (assuming every cited series is used in full). report only. usage: P"""
import sys, json, collections, numpy as np, pandas as pd
P = sys.argv[1]; fl = {}; F = {}
for fn in ("a1_filelist.jsonl", "b4_filelist.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "cel" in x or x["gse"] not in fl: fl[x["gse"]] = x
for fn in ("a1_fp.jsonl", "b4_fp.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "h" in x and x["nu"] >= 50: F[x["gsm"]] = x["h"]
BAD = set(open(f"{P}/results/b4_gc_conflict_groups.txt").read().split()); S = {}
for a, x in fl.items():
    c = {q[0] for q in x.get("cel", [])}
    k = {z for z in c if z in F}
    if c and len(k) >= .8 * len(c): S[a] = k
M = {}
for l in open(f"{P}/data/b4_series_all.jsonl"): x = json.loads(l); M[x["gse"]] = x
I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
pm = lambda a: set(str(p) for p in ((M.get(a) or {}).get("pmids") or [])) | set(str(p) for p in ((I.get(a) or {}).get("pmids") or []))
g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED")][["ext", "acc"]].drop_duplicates(); g = g[g.acc.isin(set(S))]; g = g[[p not in pm(a) for p, a in zip(g.ext, g.acc)]]
D = pd.read_csv(f"{P}/results/b4c_papers.tsv", sep="\t", dtype={"pmid": str}); L = g.groupby("ext").acc.apply(list).to_dict(); rows = []
for r in D.itertuples():
    ser = L.get(r.pmid, []); nom = sum(len(S[a]) for a in ser); U = set().union(*[S[a] for a in ser]) if ser else set(); fp = {(F[x] if F[x] not in BAD else x) for x in U}
    rows.append({"pmid": r.pmid, "N": r.N, "val": r.val, "n_series": len(ser), "nominal": nom, "unique_gsm": len(U), "unique_array": len(fp)})
T = pd.DataFrame(rows); T["hidden"] = (T.unique_gsm - T.unique_array) / T.unique_gsm; T["total"] = (T.nominal - T.unique_array) / T.nominal; T.to_csv(f"{P}/results/c5_papers.tsv", sep="\t", index=False); A = T[T.N]
q = lambda v: [round(float(z), 3) for z in np.percentile(v, [25, 50, 75, 90])]
print("papers", len(T), "affected", len(A)); print("affected papers: hidden redundancy (different accession, same array) as share of distinct accessions, quartiles+p90:", q(A.hidden)); print("affected papers: total redundancy (incl. same accession in several series):", q(A.total))
print("affected papers with >=10% hidden redundancy:", int((A.hidden >= .1).sum()), f"{(A.hidden >= .1).mean():.3f}", "| >=25%:", int((A.hidden >= .25).sum()), f"{(A.hidden >= .25).mean():.3f}")
print("sum over affected papers: nominal", int(A.nominal.sum()), "distinct accessions", int(A.unique_gsm.sum()), "distinct arrays", int(A.unique_array.sum()), "hidden extra", int((A.unique_gsm - A.unique_array).sum()))
print("validation-type affected: hidden quartiles", q(A[A.val].hidden)); print("unaffected papers: same-accession redundancy median", float(((T[~T.N].nominal - T[~T.N].unique_gsm) / T[~T.N].nominal).median()))
print("median nominal vs unique among affected:", A.nominal.median(), A.unique_array.median())
