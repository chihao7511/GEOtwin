#!/usr/bin/env python
"""gu90: Europe PMC full-text XML for candidate papers; condensed passages; outcome-blind prefilter. usage: P"""
import sys, os, re, json, time, html, requests, pandas as pd
from concurrent.futures import ThreadPoolExecutor
P = sys.argv[1]; UA = {"User-Agent": "research-client/1.0"}; D = f"{P}/data/c4_xml"; os.makedirs(D, exist_ok=True)
X = pd.read_csv(f"{P}/results/c1_papers.tsv", sep="\t", dtype={"pmid": str}); m60 = set(pd.read_csv(f"{P}/results/a2_manual60.tsv", sep="\t", dtype=str).pmid); A = {}
for l in open(f"{P}/data/c1_abstracts.jsonl"): x = json.loads(l); A[x["pmid"]] = x
V = X[X.val & X.N & ~X.pmid.isin(m60)].copy(); V["nps"] = [len({s for z in str(p).split(";") for s in z.split("|")}) for p in V.pairs]; V = V[(V.n - V.nps >= 1) & [(A.get(p) or {}).get("infull") == "Y" for p in V.pmid]]
pmc = {}
for l in open(f"{P}/data/epmc_geo_all.jsonl"):
    x = json.loads(l)
    if x.get("pmid") and x.get("pmcid"): pmc[str(x["pmid"])] = x["pmcid"]
V["pmcid"] = V.pmid.map(pmc); print("candidates", len(V), "with pmcid", int(V.pmcid.notna().sum()), flush=True); V = V[V.pmcid.notna()]
def get(c):
    p = f"{D}/{c}.xml"
    if os.path.exists(p) and os.path.getsize(p) > 2000: return 1
    for k in range(4):
        try:
            r = requests.get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={c[3:]}", headers=UA, timeout=90); time.sleep(.5)
            if r.status_code == 200 and b"<body" in r.content: open(p, "wb").write(r.content); return 1
            if r.status_code == 200: return 0
        except Exception: pass
        time.sleep(3 * (k + 1))
    return 0
with ThreadPoolExecutor(2) as ex: ok = list(ex.map(get, V.pmcid))
V["xml"] = ok; print("xml ok", int(sum(ok)), flush=True)
TAG = re.compile(r"<[^>]+>"); MET = re.compile(r"\bAUCs?\b|\bAUROC|area under|C[- ]ind(?:ex|ices)|concordance", re.I); GSE = re.compile(r"GSE\d{3,6}")
def clean(t): return re.sub(r"\s+", " ", html.unescape(TAG.sub(" ", t))).strip()
def units(x):
    b = re.sub(r"<front[ >].*?</front>|<back[ >].*?</back>", " ", x, flags=re.S); U = []
    for m in re.finditer(r"<table-wrap.*?</table-wrap>", b, re.S):
        cap = re.search(r"<caption.*?</caption>", m.group(0), re.S); c = clean(cap.group(0)) if cap else ""
        for r in re.finditer(r"<tr.*?</tr>", m.group(0), re.S): U.append(("table", (c[:120] + " :: " if c else "") + " | ".join(clean(z) for z in re.findall(r"<t[dh].*?</t[dh]>", r.group(0), re.S))))
    b2 = re.sub(r"<table-wrap.*?</table-wrap>", " ", b, flags=re.S)
    for m in re.finditer(r"<fig[ >].*?</fig>", b2, re.S): U.append(("figure", clean(m.group(0))))
    b3 = re.sub(r"<fig[ >].*?</fig>", " ", b2, flags=re.S)
    for m in re.finditer(r"<p[ >].*?</p>", b3, re.S): U.append(("text", clean(m.group(0))))
    a = re.search(r"<abstract.*?</abstract>", x, re.S)
    if a: U.insert(0, ("abstract", clean(a.group(0))))
    return U
os.makedirs(f"{P}/data/c4_txt", exist_ok=True); rows = []
for r in V[V.xml == 1].itertuples():
    x = open(f"{D}/{r.pmcid}.xml", encoding="utf8", errors="replace").read(); U = units(x); g = set()
    for k, t in U:
        if MET.search(t): g |= set(GSE.findall(t))
    keep = [(k, t) for k, t in U if GSE.search(t) or (MET.search(t) and re.search(r"validat|training|test set|cohort|dataset|external", t, re.I)) or k == "abstract"]; out = []; n = 0
    for k, t in sorted(keep, key=lambda z: (0 if z[0] == "abstract" else 1 if GSE.search(z[1]) else 2)):
        t = t[:1800]
        if n + len(t) > 22000: break
        out.append(f"[{k}] {t}"); n += len(t)
    open(f"{P}/data/c4_txt/{r.pmid}.txt", "w").write("\n".join(out)); rows.append({"pmid": r.pmid, "pmcid": r.pmcid, "n_gse_with_metric": len(g), "chars": n, "all_gse": len(set(GSE.findall(x)))})
T = pd.DataFrame(rows); T["pre"] = T.n_gse_with_metric >= 2; T.to_csv(f"{P}/results/c4_candidates.tsv", sep="\t", index=False); print("condensed", len(T), "prefilter pass", int(T.pre.sum()), "median chars", T.chars.median(), flush=True)
import numpy as np
Q = T[T.pre].sort_values("pmid").reset_index(drop=True); Q = Q.iloc[np.random.default_rng(20261229).permutation(len(Q))].head(300); Q.to_csv(f"{P}/results/c4_sample.tsv", sep="\t", index=False); print("sample", len(Q), "chars total", int(Q.chars.sum()))
