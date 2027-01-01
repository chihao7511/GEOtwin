#!/usr/bin/env python
"""gu89: annotate non-CEL raw-file twin pairs (platform maker), and combined paper-side incidence across array platforms. report only. usage: P"""
import sys, re, json, time, itertools, collections, requests, pandas as pd
P = sys.argv[1]; UA = {"User-Agent": "research-client/1.0"}; T = pd.read_csv(f"{P}/results/b10_twin_series_pairs_all.tsv", sep="\t", dtype=str); T["ov"] = T.ov.astype(float); T["n"] = T.n.astype(int)
G = sorted({g for c in ("gpl1", "gpl2") for v in T[c].dropna() for g in v.split(";")}); ti = {}
try: ti = json.load(open(f"{P}/data/b10_gpl_titles.json"))
except Exception: pass
for g in G:
    if g in ti: continue
    for k in range(4):
        try:
            r = requests.get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL{g}&targ=self&form=text&view=brief", headers=UA, timeout=40)
            if r.status_code == 200:
                m = re.search(r"!Platform_title = (.*)", r.text); mm = re.search(r"!Platform_manufacturer = (.*)", r.text); ti[g] = [(m.group(1).strip() if m else ""), (mm.group(1).strip() if mm else "")]; break
        except Exception: pass
        time.sleep(3)
    time.sleep(.4)
json.dump(ti, open(f"{P}/data/b10_gpl_titles.json", "w"))
def maker(v):
    s = " ".join(" ".join(ti.get(g, ["", ""])) for g in str(v).split(";")).lower()
    for k, w in (("Agilent", "agilent"), ("Illumina", "illumina"), ("NanoString", "nanostring"), ("NimbleGen", "nimblegen"), ("Affymetrix", "affymetrix")):
        if w in s: return k
    return "Other"
T["maker1"] = T.gpl1.map(maker); T["maker2"] = T.gpl2.map(maker); T.to_csv(f"{P}/results/b10_pairs_annot.tsv", sep="\t", index=False)
print("pairs by maker:", collections.Counter(T.maker1).most_common(), "| cross-maker pairs", int((T.maker1 != T.maker2).sum()))
print("pairs ov>=0.5:", int((T.ov >= .5).sum()), "ov>=0.9:", int((T.ov >= .9).sum()), "median ov", round(T.ov.median(), 3))
for r in T.sort_values("n", ascending=False).head(12).itertuples(): print(r.g1, r.g2, r.n, round(r.ov, 2), r.maker1, ti.get(str(r.gpl1).split(";")[0], [""])[0][:60], r.y1, r.y2)
# combined paper-side: Affymetrix CEL layer + non-CEL raw-file layer
A = pd.read_csv(f"{P}/results/b4c_papers.tsv", sep="\t", dtype={"pmid": str}); val = set(str(json.loads(l)["pmid"]) for l in open(f"{P}/data/epmc_validation_genre.jsonl"))
B = pd.read_csv(f"{P}/results/b10_papers_all.tsv", sep="\t", dtype={"pmid": str}); B["N"] = B.N.astype(str) == "True"
av = A[A.val]; ids = set(av.pmid) | set(B.pmid); hit = set(av[av.N].pmid) | set(B[B.N].pmid)
print(f"validation-type papers evaluable on either layer: {len(ids)}; with a twin pair on either layer: {len(hit)} = {len(hit)/len(ids):.4f}; non-CEL layer adds {len(set(B[B.N].pmid) - set(av[av.N].pmid))} papers not flagged by the CEL layer; papers evaluable only on the non-CEL layer: {len(set(B.pmid) - set(av.pmid))}")
# all papers (not only validation type) on the non-CEL layer: recompute quickly from the pair table and geo.csv
I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
ev = set(pd.read_csv(f"{P}/results/b10_papers_all.tsv", sep="\t", dtype=str).pairs.dropna().str.split(";").explode().str.split("|").explode())
