#!/usr/bin/env python
"""gu94: add non-Affymetrix raw-file fingerprints to the tool index (kind='raw') and replay the non-Affymetrix validation-type papers through the index. usage: P"""
import sys, os, re, json, time, shutil, sqlite3, itertools, collections, pandas as pd
P = sys.argv[1]; db = f"{P}/tool/geotwin.sqlite"
if not os.path.exists(f"{P}/tool/geotwin_v1_affy_rnaseq.sqlite"): shutil.copy(db, f"{P}/tool/geotwin_v1_affy_rnaseq.sqlite")
c = sqlite3.connect(db); c.execute("DELETE FROM fp WHERE kind='raw'"); FP = collections.defaultdict(dict)
for l in open(f"{P}/data/b10_fp.jsonl"):
    x = json.loads(l)
    if "h" in x and x["nu"] >= 50: FP[x["gsm"]][x["f"]] = x["h"]
have = {g for (g,) in c.execute("SELECT gsm FROM fp")}; I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
rows = [(g, "r:" + d[sorted(d)[0]], "raw") for g, d in FP.items() if g not in have]; c.executemany("INSERT INTO fp VALUES(?,?,?)", rows)
hs = {a for (a,) in c.execute("SELECT DISTINCT gse FROM sg")}; ns = 0
for l in open(f"{P}/data/b10_filelist.jsonl"):
    x = json.loads(l); G = {g for g, f, s in x.get("files", []) if g in FP}
    if not G or x["gse"] in hs: continue
    c.executemany("INSERT INTO sg VALUES(?,?)", [(x["gse"], g) for g in G]); i = I.get(x["gse"], {}); c.execute("INSERT OR IGNORE INTO meta VALUES(?,?,?,?,?)", (x["gse"], i.get("pdat"), str(i.get("gpl")), i.get("n"), i.get("title"))); ns += 1
c.commit(); print("added raw fingerprints", len(rows), "series", ns, "| index now:", c.execute("SELECT kind,count(*) FROM fp GROUP BY kind").fetchall(), "series", c.execute("SELECT count(DISTINCT gse) FROM sg").fetchone()[0], "size MB", round(os.path.getsize(db) / 1e6))
def S(a): return {g: h for g, h in c.execute("SELECT sg.gsm, fp.h FROM sg JOIN fp ON fp.gsm=sg.gsm WHERE sg.gse=?", (a,))}
def flagged(L):
    M = {a: S(a) for a in L}
    for a, b in itertools.combinations(L, 2):
        A, B = M[a], M[b]
        if not A or not B or set(A) <= set(B) or set(B) <= set(A): continue
        hb = collections.defaultdict(set)
        for g, h in B.items(): hb[h].add(g)
        if any(any(g2 != g and g2 not in A and g not in B for g2 in hb.get(h, ())) for g, h in A.items()): return True
    return False
D = pd.read_csv(f"{P}/results/b10_papers_all.tsv", sep="\t", dtype=str); T = pd.read_csv(f"{P}/results/b10_twin_series_pairs_all.tsv", sep="\t"); t0 = time.time(); hit = 0
for r in T.itertuples(): hit += flagged([r.g1, r.g2])
print("pairs recovered by the index", hit, "/", len(T))
# replay papers: need each paper's series list
val = set(str(json.loads(l)["pmid"]) for l in open(f"{P}/data/epmc_validation_genre.jsonl")); pm = lambda a: set(str(p) for p in ((I.get(a) or {}).get("pmids") or []))
g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED") & g.ext.isin(set(D.pmid))][["ext", "acc"]].drop_duplicates(); g = g[g.acc.isin({a for (a,) in c.execute("SELECT DISTINCT sg.gse FROM sg JOIN fp ON fp.gsm=sg.gsm WHERE fp.kind='raw'")})]; g = g[[p not in pm(a) for p, a in zip(g.ext, g.acc)]]
L = g.groupby("ext").acc.apply(sorted).to_dict(); t0 = time.time(); res = {p: flagged(L.get(p, [])) for p in D.pmid}; ref = dict(zip(D.pmid, D.N == "True"))
print("replay papers", len(D), "seconds", round(time.time() - t0, 1), "flagged", sum(res.values()), "reference", sum(ref.values()), "both", sum(res[p] and ref[p] for p in ref), "tool only", sum(res[p] and not ref[p] for p in ref), "reference only", sum(ref[p] and not res[p] for p in ref))
