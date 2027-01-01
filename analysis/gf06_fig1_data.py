# gf06: per-series tables for Fig. 1 (same definitions as gu67c for Affymetrix; index-based for the other platforms)
import sys, json, re, sqlite3, collections, numpy as np, pandas as pd
P = sys.argv[1]; src = open(P + "/scripts/gu67c_b4_cons.py").read(); cut = src.index("\nrows = []\nfor (a, b), v in tw.items():"); g = {"__name__": "gu67c"}; sys.argv = ["x", P]; exec(compile(src[:cut], "gu67c_head", "exec"), g)
ev, S, dupg, year, F, M, I = g["ev"], g["S"], g["dupg"], g["year"], g["F"], g["M"], g["I"]
T = pd.DataFrame([dict(gse=a, year=year(a), n=len(S[a]), ndup=len(S[a] & dupg), gpl=(M.get(a) or {}).get("gpl") or (I.get(a) or {}).get("gpl")) for a in sorted(ev)]); T.to_csv(P + "/results/figdata/f1_series_affy.tsv", sep="\t", index=False)
print("affy series", len(T), "arrays in >=1 series", len(g["G0"]), "dup", len(dupg), "share of series with any dup %.3f" % (T.ndup > 0).mean(), "year0", int((T.year == 0).sum()))
A = pd.read_csv(P + "/results/b4c_pairs_annot.tsv", sep="\t"); adj = collections.defaultdict(set)
for a, b in zip(A.g1, A.g2): adj[a].add(b); adj[b].add(a)
comp = {"GSE14333"}; st = ["GSE14333"]
while st:
    for y in adj[st.pop()]:
        if y not in comp: comp.add(y); st.append(y)
pd.DataFrame([dict(gse=a, gsm=x, h=F[x]["h"], year=year(a)) for a in sorted(comp) for x in sorted(S[a])]).to_csv(P + "/results/figdata/f1a_members.tsv", sep="\t", index=False); print("component of GSE14333:", len(comp), sorted(comp))
con = sqlite3.connect(P + "/tool/geotwin.sqlite"); out = []
for kind in ("raw", "rnaseq"):
    D = pd.read_sql("select sg.gse, sg.gsm, fp.h from sg join fp on fp.gsm = sg.gsm where fp.kind = '%s'" % kind, con); ns = D.groupby("h").gse.agg(lambda s: frozenset(s)); gs = D.groupby("h").gsm.nunique()
    ser_of = D.groupby("gsm").gse.agg(lambda s: frozenset(s)); D["hs"] = D.h.map(ns); D["ng"] = D.h.map(gs)
    # a sample has a copy elsewhere if another GSM with the same fingerprint sits in a series that does not contain this sample
    sets = D.groupby("h").apply(lambda d: {x: ser_of[x] for x in d.gsm.unique()}) if False else None
    byh = collections.defaultdict(dict)
    for gsm, h in zip(D.gsm, D.h): byh[h][gsm] = ser_of[gsm]
    dup = set()
    for h, m in byh.items():
        if len(m) < 2: continue
        ks = list(m)
        for i in range(len(ks)):
            for j in range(i + 1, len(ks)):
                if not (m[ks[i]] & m[ks[j]]): dup.add(ks[i]); dup.add(ks[j])
    D["dup"] = D.gsm.isin(dup); X = D.drop_duplicates(["gse", "gsm"]).groupby("gse").agg(n=("gsm", "size"), ndup=("dup", "sum")).reset_index(); X["kind"] = kind; out.append(X)
    print(kind, "samples", D.gsm.nunique(), "with copy elsewhere", len(dup), "%.4f" % (len(dup) / D.gsm.nunique()), "series", len(X))
X = pd.concat(out); meta = pd.read_sql("select gse, pdat from meta", con); X = X.merge(meta, on="gse", how="left"); X["year"] = X.pdat.astype(str).str.extract(r"(\d{4})")[0].fillna("0").astype(int); X.to_csv(P + "/results/figdata/f1g_series_other.tsv", sep="\t", index=False); print(X.groupby("kind").year.apply(lambda s: (s == 0).mean())); print("GF06_DONE")
