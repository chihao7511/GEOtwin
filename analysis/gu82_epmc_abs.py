#!/usr/bin/env python
"""gu82: Europe PMC abstracts for the 28,593 papers (C1) and full-text phrase hits (C3). resumable. usage: P"""
import sys, json, time, requests, pandas as pd
P = sys.argv[1]; UA = {"User-Agent": "research-client/1.0"}; U = "https://www.ebi.ac.uk/europepmc/webservices/rest/searchPOST"
D = pd.read_csv(f"{P}/results/b4c_papers.tsv", sep="\t", dtype={"pmid": str}); ids = list(D.pmid); out = f"{P}/data/c1_abstracts.jsonl"; done = set()
try:
    for l in open(out): done.add(json.loads(l)["pmid"])
except FileNotFoundError: pass
todo = [p for p in ids if p not in done]; print("papers", len(ids), "todo", len(todo), flush=True)
def post(q, cursor="*", rt="core", ps=100):
    for k in range(6):
        try:
            r = requests.post(U, data={"query": q, "format": "json", "resultType": rt, "pageSize": ps, "cursorMark": cursor}, headers=UA, timeout=120)
            if r.status_code == 200 and r.text.lstrip().startswith("{"): return r.json()
        except Exception as e: pass
        time.sleep(5 * (k + 1))
    return None
with open(out, "a") as f:
    for i in range(0, len(todo), 80):
        b = todo[i:i + 80]; j = post("SRC:MED AND (" + " OR ".join(f"EXT_ID:{p}" for p in b) + ")"); got = set()
        if j:
            for x in j.get("resultList", {}).get("result", []):
                p = str(x.get("pmid") or x.get("id")); got.add(p); f.write(json.dumps({"pmid": p, "abs": x.get("abstractText"), "cited": x.get("citedByCount"), "oa": x.get("isOpenAccess"), "infull": x.get("inEPMC")}) + "\n")
            for p in b:
                if p not in got: f.write(json.dumps({"pmid": p, "abs": None, "miss": True}) + "\n")
        f.flush()
        if (i // 80) % 25 == 0: print(i, len(todo), flush=True)
        time.sleep(.3)
print("ABS_DONE", flush=True)
Q = {"doppelgangR": '"doppelgangR"', "dupwords": 'BODY:("duplicate samples" OR "duplicated samples" OR "overlapping samples" OR "sample overlap" OR "same samples")'}; res = {}
for k, q in Q.items():
    cur = "*"; S = set(); n = None
    while True:
        j = post(q + " AND SRC:MED", cur, "idlist", 1000)
        if not j: break
        n = j.get("hitCount"); r = j.get("resultList", {}).get("result", []); S |= {str(x.get("pmid") or x.get("id")) for x in r}; nx = j.get("nextCursorMark")
        if not r or not nx or nx == cur: break
        cur = nx; time.sleep(.3)
    res[k] = sorted(S); print(k, "hitCount", n, "collected", len(S), flush=True)
json.dump(res, open(f"{P}/data/c3_hits.json", "w")); print("C3_DONE", flush=True)
