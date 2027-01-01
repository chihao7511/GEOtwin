#!/usr/bin/env python
"""gu01_ena_dump.py OUTDIR NWORK -- dump ENA read_run metadata (all runs) in first_public windows; resumable."""
import sys, os, time, datetime as dt, requests
from concurrent.futures import ThreadPoolExecutor
OUT, NW = sys.argv[1], int(sys.argv[2])
F = "run_accession,experiment_accession,study_accession,sample_accession,tax_id,read_count,base_count,library_layout,library_strategy,library_source,library_selection,instrument_platform,instrument_model,first_public,experiment_alias,study_alias,center_name"
URL = "https://www.ebi.ac.uk/ena/portal/api/search"
def windows():
    w = [("2000-01-01", "2009-12-31")]; d = dt.date(2010, 1, 1); end = dt.date(2026, 12, 31)
    while d <= end:
        step = 15 if d.year >= 2019 else 31
        e = min(d + dt.timedelta(days=step - 1), end); w.append((d.isoformat(), e.isoformat())); d = e + dt.timedelta(days=1)
    return w
def one(w):
    a, b = w; fn = f"{OUT}/ena_{a}_{b}.tsv"
    if os.path.exists(fn + ".ok"): return a, -1
    for k in range(6):
        try:
            with requests.get(URL, params={"result": "read_run", "query": f"first_public>={a} AND first_public<={b}", "fields": F, "format": "tsv", "limit": 0}, headers={"User-Agent": "research-client/1.0"}, stream=True, timeout=(30, 900)) as r:
                if r.status_code == 204: open(fn, "w").close(); open(fn + ".ok", "w").write("0"); return a, 0
                if r.status_code != 200: raise RuntimeError(r.status_code)
                n = 0
                with open(fn + ".part", "wb") as fo:
                    for ch in r.iter_content(1 << 20): fo.write(ch); n += len(ch)
            cnt = requests.get("https://www.ebi.ac.uk/ena/portal/api/count", params={"result": "read_run", "query": f"first_public>={a} AND first_public<={b}"}, timeout=120).text.split()[-1]
            rows = sum(1 for _ in open(fn + ".part", "rb")) - 1
            if int(cnt) != rows: raise RuntimeError(f"count mismatch {cnt} {rows}")
            os.replace(fn + ".part", fn); open(fn + ".ok", "w").write(str(rows)); return a, rows
        except Exception as e:
            print("retry", a, b, k, repr(e)[:200], flush=True); time.sleep(20 * (k + 1))
    return a, None
if __name__ == "__main__":
    W = windows(); print("windows", len(W), flush=True); tot = 0
    with ThreadPoolExecutor(NW) as ex:
        for a, n in ex.map(one, W):
            if n is None: print("FAILED", a, flush=True)
            elif n >= 0: tot += n; print("ok", a, n, tot, flush=True)
    print("ENA_DUMP_DONE", tot, flush=True)
