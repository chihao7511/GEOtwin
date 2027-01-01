#!/usr/bin/env python
"""gu12: U3 paper-side prevalence. D = papers citing >=1 valid pair of third-party eligible GSEs; N = those with >=1 twinned pair."""
import sys, json, pickle, collections, itertools, pandas as pd, numpy as np
P = sys.argv[1]
g = pd.read_csv(f"{P}/data/geo.csv"); g.columns = ["acc", "pmcid", "extid", "source"]; g["acc"] = g.acc.str.strip().str.upper(); g = g[g.acc.str.match(r"^GSE\d+$")]
g = g[g.source == "MED"].copy(); g["pmid"] = g.extid.astype(str)          # 实现说明：只算有 PubMed 编号的论文（预印本无法判定是否自家数据）
GS = pickle.load(open(f"{P}/data/gse_samples.pkl", "rb")); info = {}
for l in open(f"{P}/data/gse_info.jsonl"):
    x = json.loads(l); info[x["gse"]] = x
T = pd.read_csv(f"{P}/results/twinned_gse_pairs.tsv", sep="\t"); tw = {}; 
for r in T.itertuples(): tw[(r.g1, r.g2)] = r; tw[(r.g2, r.g1)] = r
partners = collections.defaultdict(set)
for a, b in tw: partners[a].add(b)
val = set(); yr = {}
for l in open(f"{P}/data/epmc_validation_genre.jsonl"):
    x = json.loads(l); 
    if x.get("pmid"): val.add(str(x["pmid"]))
for l in open(f"{P}/data/epmc_geo_all.jsonl"):
    x = json.loads(l)
    if x.get("pmid"): yr[str(x["pmid"])] = int(x["pubYear"]) if x.get("pubYear") else 0
valid = lambda a, b: not (GS[a] <= GS[b] or GS[b] <= GS[a])
rows = []; typ_val = collections.Counter(); typ_all = collections.Counter()
for pmid, d in g.groupby("pmid"):
    cited = set(d.acc); 
    for a in cited:
        t = (info.get(a) or {}).get("type") or "NA"; own = pmid in ((info.get(a) or {}).get("pmids") or [])
        if not own:
            k = "array" if "array" in t.lower() and "sequencing" not in t.lower() else ("seq" if "sequencing" in t.lower() and "array" not in t.lower() else "other")
            typ_all[k] += 1
            if pmid in val: typ_val[k] += 1
    R = sorted(a for a in cited if a in GS and pmid not in ((info.get(a) or {}).get("pmids") or []))
    if len(R) < 2: continue
    inD = False
    for a, b in itertools.combinations(R, 2):
        if valid(a, b): inD = True; break
    if not inD: continue
    hits = [(a, b) for a in R for b in partners[a] if b in R and a < b and valid(a, b)]
    ex = [h for h in hits if tw[h].n_exact > 0]; ov = [h for h in hits if tw[h].overlap >= .5]
    rows.append({"pmid": pmid, "nR": len(R), "N": len(hits) > 0, "N_exact": len(ex) > 0, "N_ov50": len(ov) > 0, "exposed": any(a in partners for a in R), "val": pmid in val, "year": yr.get(pmid, 0), "pairs": ";".join(f"{a}|{b}" for a, b in hits)})
D = pd.DataFrame(rows); D.to_csv(f"{P}/results/u3_papers.tsv", sep="\t", index=False)
def rate(x): n = int(x.N.sum()); d = len(x); return {"N": n, "D": d, "rate": round(n / max(d, 1), 5), "N_exact": int(x.N_exact.sum()), "N_ov50": int(x.N_ov50.sum())}
res = {"P1_all": rate(D), "P1b_validation": rate(D[D.val]), "exposed": rate(D[D.exposed]), "exposed_validation": rate(D[D.exposed & D.val]),
       "by_year": {int(y): rate(x) for y, x in D[D.year >= 2012].groupby("year")}, "by_year_validation": {int(y): rate(x) for y, x in D[(D.year >= 2012) & D.val].groupby("year")},
       "papers_with_pmid_citing_GSE": int(g.pmid.nunique()), "validation_genre_pmids": len(val), "type_share_validation": dict(typ_val), "type_share_all": dict(typ_all)}
res["P1_pass"] = res["P1_all"]["rate"] >= .05; res["P1b_pass"] = res["P1b_validation"]["rate"] >= .05; res["U3_pass"] = res["P1_pass"] or res["P1b_pass"]
tv = sum(typ_val.values()); res["array_share_validation"] = round(typ_val["array"] / max(tv, 1), 4); res["A1_trigger"] = (not res["U3_pass"]) and res["array_share_validation"] >= .5
json.dump(res, open(f"{P}/results/u3_summary.json", "w"), indent=1, ensure_ascii=False); print(json.dumps(res, indent=1))
pc = collections.Counter(p for s in D.pairs[D.N] for p in s.split(";")); print("top pairs", pc.most_common(25)); print("U3_DONE")
