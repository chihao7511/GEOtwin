#!/usr/bin/env python
"""gu11c: same two Europe PMC queries as gu11, split by PUB_YEAR, 8 workers; a page without hitCount is an error and is retried; each year must match its hitCount."""
import sys, json, time, requests
from concurrent.futures import ThreadPoolExecutor
P = sys.argv[1]; U = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
Q = {"epmc_validation_genre": "ACCESSION_TYPE:geo AND (\"external validation\" OR \"independent validation\" OR \"validation cohort\" OR \"validation set\" OR \"validation dataset\" OR \"training set\" OR \"training cohort\")", "epmc_geo_all": "ACCESSION_TYPE:geo"}
def page(q, cur):
    for k in range(8):
        try:
            r = requests.get(U, params={"query": q, "format": "json", "resultType": "lite", "pageSize": 1000, "cursorMark": cur}, headers={"User-Agent": "research-client/1.0"}, timeout=90); j = r.json()
            if r.status_code == 200 and "hitCount" in j: return j
            msg = str(j)[:150]
        except Exception as e: msg = repr(e)[:150]
        print("retry", q[-30:], k, msg, flush=True); time.sleep(3 * (k + 1))
    raise RuntimeError("page failed " + q)
def one(t):
    name, y = t; q = f"({Q[name]}) AND " + (f"PUB_YEAR:{y}" if y != "old" else "PUB_YEAR:[1900 TO 2009]"); cur = "*"; seen = {}; hc = None
    while True:
        j = page(q, cur); hc = j["hitCount"]; res = j.get("resultList", {}).get("result", [])
        for x in res: seen[(x.get("source"), x.get("id"))] = {k: x.get(k) for k in ["id", "source", "pmid", "pmcid", "pubYear", "journalTitle", "pubType", "title"]}
        nxt = j.get("nextCursorMark")
        if not res or not nxt or nxt == cur: break
        cur = nxt
    ok = len(seen) == hc; print(name, y, len(seen), hc, "OK" if ok else "MISMATCH", flush=True); return name, list(seen.values()), ok
jobs = [(n, y) for n in Q for y in ["old"] + list(range(2010, 2028))]; out = {n: [] for n in Q}; allok = True
with ThreadPoolExecutor(8) as ex:
    for n, v, ok in ex.map(one, jobs): out[n] += v; allok &= ok
for n in Q:
    with open(f"{P}/data/{n}.jsonl", "w") as f: f.writelines(json.dumps(x) + "\n" for x in out[n])
    print("TOTAL", n, len(out[n]), "global hitCount", page(Q[n], "*")["hitCount"], flush=True)
print("FETCH_DONE allok", allok, flush=True)
