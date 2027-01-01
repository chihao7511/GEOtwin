import sys, json, time, requests
P = sys.argv[1]; S = requests.Session(); S.headers["User-Agent"] = "research-client/1.0"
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
