#!/usr/bin/env python
"""gu88 gate R1: whole-file comparison of sampled raw-file twin pairs. usage: P"""
import sys, os, gzip, hashlib, time, requests, pandas as pd
P = sys.argv[1]; TAG = sys.argv[2] if len(sys.argv) > 2 else ""; D = pd.read_csv(f"{P}/results/b10_r1_sample{TAG}.tsv", sep="\t"); os.makedirs(f"{P}/data/b10_full", exist_ok=True); UA = {"User-Agent": "research-client/1.0"}
def fetch(gsm, name):
    p = f"{P}/data/b10_full/{name}"
    if os.path.exists(p) and os.path.getsize(p) > 0: return p
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{requests.utils.quote(name)}"
    for k in range(6):
        try:
            r = requests.get(u, headers=UA, timeout=300, stream=True)
            if r.status_code == 200:
                with open(p + ".part", "wb") as f:
                    for ch in r.iter_content(1 << 20): f.write(ch)
                os.rename(p + ".part", p); return p
        except Exception: pass
        time.sleep(5 * (k + 1))
    return None
def content(p): return gzip.open(p, "rb").read() if open(p, "rb").read(2) == b"\x1f\x8b" else open(p, "rb").read()
rows = []
for r in D.itertuples():
    pa, pb = fetch(r.a, r.fa), fetch(r.b, r.fb)
    if not pa or not pb: rows.append({"a": r.a, "b": r.b, "status": "download failed"}); continue
    A, B = content(pa), content(pb); idat = r.fa.lower().replace(".gz", "").endswith(".idat")
    if idat: da, db = A[1024:], B[1024:]; n = len(da)
    else:
        la = [x.rstrip(b"\r") for x in A.split(b"\n")][32:]; lb = [x.rstrip(b"\r") for x in B.split(b"\n")][32:]; da, db = la, lb; n = len(la)
    rows.append({"a": r.a, "b": r.b, "fa": r.fa, "fb": r.fb, "status": "ok", "bytes_a": len(A), "bytes_b": len(B), "whole_identical": hashlib.sha256(A).digest() == hashlib.sha256(B).digest(), "data_identical": da == db, "data_units": n, "same_name_tail": r.fa.split("_", 1)[-1] == r.fb.split("_", 1)[-1]})
    print(rows[-1], flush=True)
T = pd.DataFrame(rows); T.to_csv(f"{P}/results/b10_r1{TAG}.tsv", sep="\t", index=False); ok = T[T.status == "ok"]
print("R1 pairs", len(T), "compared", len(ok), "data identical", int(ok.data_identical.sum()), "whole file identical", int(ok.whole_identical.sum()), "PASS" if ok.data_identical.sum() >= 57 else "FAIL")
