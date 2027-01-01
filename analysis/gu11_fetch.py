#!/usr/bin/env python
"""gu11: (a) GEO esummary for every GSE in geo.csv or ARCHS4-eligible: pubmed ids, type, taxon, gpl, n_samples; (b) Europe PMC validation-genre paper list + all ACCESSION_TYPE:geo papers with pubYear."""
import sys, os, re, json, time, pickle, pandas as pd, requests
P = sys.argv[1]; S = requests.Session(); S.headers["User-Agent"] = "research-client/1.0"
g = pd.read_csv(f"{P}/data/geo.csv"); g.columns = ["acc", "pmcid", "extid", "source"]; g["acc"] = g.acc.str.strip().str.upper()
gs = set(g.acc[g.acc.str.match(r"^GSE\d+$")]) | set(pickle.load(open(f"{P}/data/gse_samples.pkl", "rb")).keys()); print("GSE to fetch", len(gs), flush=True)
out = f"{P}/data/gse_info.jsonl"; done = set(json.loads(l)["gse"] for l in open(out)) if os.path.exists(out) else set(); todo = sorted(gs - done); fo = open(out, "a")
for a in range(0, len(todo), 300):
    ids = [str(200000000 + int(x[3:])) for x in todo[a:a + 300]]
    for k in range(6):
        try:
            r = S.post("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi", data={"db": "gds", "id": ",".join(ids), "retmode": "json"}, timeout=90); j = r.json()["result"]; break
        except Exception as e: j = None; time.sleep(5 * (k + 1))
    if j is None: print("FAIL batch", a, flush=True); continue
    for u in j.get("uids", []):
        x = j[u]; fo.write(json.dumps({"gse": x.get("accession"), "type": x.get("gdstype"), "taxon": x.get("taxon"), "gpl": x.get("gpl"), "n": x.get("n_samples"), "pmids": [str(p) for p in x.get("pubmedids", [])], "pdat": x.get("pdat"), "title": x.get("title")}) + "\n")
    fo.flush(); time.sleep(0.4)
    if a % 6000 == 0: print("esummary", a, len(todo), flush=True)
print("GSE_INFO_DONE", flush=True)
def epmc(query, fn):
    cur = "*"; n = 0; fo = open(fn, "w")
    while True:
        for k in range(6):
            try:
                r = S.get("https://www.ebi.ac.uk/europepmc/webservices/rest/search", params={"query": query, "format": "json", "resultType": "lite", "pageSize": 1000, "cursorMark": cur}, timeout=120); j = r.json(); break
            except Exception as e: j = None; time.sleep(5 * (k + 1))
        if j is None: print("EPMC FAIL", fn, n, flush=True); return
        res = j.get("resultList", {}).get("result", [])
        for x in res: fo.write(json.dumps({k: x.get(k) for k in ["id", "source", "pmid", "pmcid", "pubYear", "journalTitle", "pubType", "title"]}) + "\n")
        n += len(res); nxt = j.get("nextCursorMark")
        if not res or not nxt or nxt == cur: break
        cur = nxt
        if n % 20000 == 0: print(fn, n, j.get("hitCount"), flush=True)
    fo.close(); print("EPMC_DONE", fn, n, j.get("hitCount"), flush=True)
epmc("ACCESSION_TYPE:geo AND (\"external validation\" OR \"independent validation\" OR \"validation cohort\" OR \"validation set\" OR \"validation dataset\" OR \"training set\" OR \"training cohort\")", f"{P}/data/epmc_validation_genre.jsonl")
epmc("ACCESSION_TYPE:geo", f"{P}/data/epmc_geo_all.jsonl")
print("FETCH_DONE", flush=True)
