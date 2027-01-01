import sys, json, collections, pandas as pd
P = sys.argv[1]; g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED")][["ext", "acc"]].drop_duplicates()
I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
val = set(str(json.loads(l)["pmid"]) for l in open(f"{P}/data/epmc_validation_genre.jsonl"))
AFF = {"570": "U133Plus2", "96": "U133A", "571": "U133A2", "97": "U133B", "6244": "HuGene1.0", "16686": "HuGene2.0", "17586": "HTA2.0", "23126": "HuGene2.0?", "3921": "HT-U133A", "8300": "U95Av2", "5175": "HuEx1.0", "17692": "HuGene2.1", "11532": "HuGene1.1", "13158": "HT-U133+PM", "13667": "U219", "15207": "PrimeView", "5188": "HuEx"}
f = lambda a: (I.get(a) or {}); g["own"] = [p in (f(a).get("pmids") or []) for p, a in zip(g.ext, g.acc)]; t = g[~g.own].copy()
t["arr"] = [("Expression profiling by array" in (f(a).get("type") or "")) and "Homo sapiens" in (f(a).get("taxon") or "") for a in t.acc]; t["aff"] = [any(x in AFF for x in str(f(a).get("gpl") or "").split(";")) for a in t.acc]; t["val"] = t.ext.isin(val)
pl = collections.Counter(x for a in t.acc[t.arr & t.val] for x in str(f(a).get("gpl")).split(";")); print(pl.most_common(25))
for nm, q in [("human expr array", t[t.arr]), ("Affy", t[t.arr & t.aff])]:
    for v in [0, 1]:
        z = q[q.val] if v else q; c = z.groupby("ext").acc.transform("size"); m = z[c >= 2]; s = m.acc.unique(); print(nm, "validation" if v else "all", "papers>=2:", m.ext.nunique(), "series:", len(s), "samples:", sum(int(f(a).get("n") or 0) for a in s), "cites", len(z))
