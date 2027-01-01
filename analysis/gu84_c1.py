#!/usr/bin/env python
"""gu84 C1: do abstract-reported AUC / C-index values rise with sample overlap? C3: awareness. usage: P"""
import sys, json, re, collections, numpy as np, pandas as pd, statsmodels.formula.api as smf
P = sys.argv[1]; D = pd.read_csv(f"{P}/results/b4c_papers.tsv", sep="\t", dtype={"pmid": str}); TP = pd.read_csv(f"{P}/results/b4c_twin_series_pairs.tsv", sep="\t"); OV = {f"{a}|{b}": o for a, b, o in zip(TP.g1, TP.g2, TP.ov)}
D["maxov"] = [max([OV.get(z, 0) for z in str(p).split(";")] or [0]) if isinstance(p, str) and p else 0. for p in D.pairs]
A = {}
for l in open(f"{P}/data/c1_abstracts.jsonl"): x = json.loads(l); A[x["pmid"]] = x
Y = {}
for l in open(f"{P}/data/epmc_geo_all.jsonl"):
    x = json.loads(l)
    if x.get("pmid"): Y[str(x["pmid"])] = x.get("pubYear")
KW = re.compile(r"(AUCs?|AUROCs?|area[s]? under [^.;]{0,60}?curves?|C[- ]ind(?:ex|ices)|concordance ind(?:ex|ices))", re.I); NUM = re.compile(r"(?<![\d.])(0\.\d{2,4}|1\.00?)(?![\d])")
def ext(t):
    al, fi = [], []
    for m in KW.finditer(t):
        w = t[m.end():m.end() + 60]; v = [float(z) for z in NUM.findall(w)]; v = [z for z in v if .5 <= z <= 1]
        if v: al += v; fi.append(v[0])
    return al, fi
rows = []
for r in D.itertuples():
    a = A.get(r.pmid) or {}; t = a.get("abs") or ""; al, fi = ext(t)
    rows.append({"pmid": r.pmid, "has_abs": bool(t), "amax": max(al) if al else np.nan, "amed": float(np.median(al)) if al else np.nan, "afirst": max(fi) if fi else np.nan, "nval": len(al), "cited": a.get("cited"), "year": Y.get(r.pmid)})
X = D.merge(pd.DataFrame(rows), on="pmid"); print("papers", len(X), "with abstract", int(X.has_abs.sum()), "with AUC/C-index value", int(X.amax.notna().sum()), f"({X.amax.notna().mean():.3f}); among exposed {X[X.N].amax.notna().mean():.3f}, unexposed {X[~X.N].amax.notna().mean():.3f}")
# anchor series = the most cited series among the series each paper uses
fl = {}; F = set()
for fn in ("a1_filelist.jsonl", "b4_filelist.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "cel" in x or x["gse"] not in fl: fl[x["gse"]] = x
for fn in ("a1_fp.jsonl", "b4_fp.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "h" in x and x["nu"] >= 50: F.add(x["gsm"])
ev = {a for a, x in fl.items() if x.get("cel") and len({q[0] for q in x["cel"]} & F) >= .8 * len({q[0] for q in x["cel"]})}
M = {}
for l in open(f"{P}/data/b4_series_all.jsonl"): x = json.loads(l); M[x["gse"]] = x
I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
pm = lambda a: set(str(p) for p in ((M.get(a) or {}).get("pmids") or [])) | set(str(p) for p in ((I.get(a) or {}).get("pmids") or []))
g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED")][["ext", "acc"]].drop_duplicates(); pop = g.acc.value_counts().to_dict(); g = g[g.acc.isin(ev)]; g = g[[p not in pm(a) for p, a in zip(g.ext, g.acc)]]
anc = g.groupby("ext").acc.apply(lambda L: max(L, key=lambda a: (pop.get(a, 0), a))).to_dict(); X["anchor"] = X.pmid.map(anc); X["ln"] = np.log2(X.n); X["E"] = X.N.astype(int); X["E50"] = (X.maxov >= .5).astype(int); X.to_csv(f"{P}/results/c1_papers.tsv", sep="\t", index=False)
def fit(Z, y, e, lab, minn=5):
    Z = Z[Z[y].notna() & Z.year.notna() & Z.anchor.notna()].copy(); c = Z.groupby("anchor")[e].agg(["sum", "size"]); keep = c[(c["sum"] >= minn) & (c["size"] - c["sum"] >= minn)].index; Z = Z[Z.anchor.isin(keep)]
    if len(Z) < 100: print(lab, "too few", len(Z)); return
    m = smf.ols(f"{y} ~ {e} + C(year) + ln + C(anchor)", Z).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(Z.anchor)[0]}); ci = m.conf_int().loc[e]
    print(f"{lab}: papers {len(Z)} (exposed {int(Z[e].sum())}), anchors {len(keep)}; raw means exposed {Z[Z[e]==1][y].mean():.4f} vs unexposed {Z[Z[e]==0][y].mean():.4f}; coef {m.params[e]:+.4f} [{ci[0]:+.4f}, {ci[1]:+.4f}] p={m.pvalues[e]:.3g}")
    return m.params[e], ci[0], ci[1]
print("== PRIMARY (registered): Amax ~ any overlapping pair"); fit(X, "amax", "E", "primary")
print("== secondary (report only)"); fit(X, "amed", "E", "median of values"); fit(X, "afirst", "E", "first value after each keyword"); fit(X[(X.E50 == 1) | (X.E == 0)], "amax", "E50", "overlap>=0.5 vs none"); fit(X[X.val], "amax", "E", "validation-type papers only")
Q = X[X.amax.notna()].copy(); Q["q"] = np.where(Q.maxov == 0, "0 none", np.where(Q.maxov < .25, "1 <0.25", np.where(Q.maxov < .5, "2 0.25-0.5", np.where(Q.maxov < .9, "3 0.5-0.9", "4 >=0.9")))); print(Q.groupby("q").amax.agg(["size", "mean", "median"]).round(4).to_string())
Z = X[X.amax.notna() & X.year.notna() & X.anchor.notna()].copy(); m = smf.ols("amax ~ E + C(year) + ln", Z).fit(); print(f"without anchor fixed effects: n {len(Z)} coef {m.params['E']:+.4f} [{m.conf_int().loc['E'][0]:+.4f}, {m.conf_int().loc['E'][1]:+.4f}]")
c = pd.to_numeric(X.cited, errors="coerce"); print("citations: affected papers total", int(c[X.N].sum()), "median", c[X.N].median(), "| unaffected median", c[~X.N].median())
# ---- C3
try:
    H = json.load(open(f"{P}/data/c3_hits.json")); ids = set(X.pmid); aff = set(X[X.N].pmid)
    for k, v in H.items():
        v = set(v); print(f"C3 {k}: hits overall {len(v)}; in the 28,593 papers {len(v & ids)}; affected {len(v & aff)}/{len(aff)} = {len(v & aff)/len(aff):.4f}; unaffected {len(v & (ids-aff))}/{len(ids-aff)} = {len(v & (ids-aff))/len(ids-aff):.4f}")
except FileNotFoundError: print("c3 not ready")
