#!/usr/bin/env python
"""gu73: diagnostics for the failed scan-time gate (report only). usage: P"""
import sys, json, re, itertools, collections, datetime, zlib, time, struct, numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
P = sys.argv[1]; F = {}; names = {}
for fn in ("a1_filelist.jsonl", "b4_filelist.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        for g, f, z in json.loads(l).get("cel", []): names.setdefault(g, f)
for fn in ("a1_fp.jsonl", "b4_fp.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "h" in x and x["nu"] >= 50: F[x["gsm"]] = x
byh = collections.defaultdict(list)
for g, x in F.items(): byh[x["h"]].append(g)
def nd(s):
    if not s: return None
    m = re.match(r"(\d\d)/(\d\d)/(\d{2,4}) (.*)", s)
    if m: y = int(m.group(3)); y = y if y > 99 else (1900 + y if y > 80 else 2000 + y); return f"{y}-{m.group(1)}-{m.group(2)}T{m.group(4)}"
    return s
def dt(s):
    try: return datetime.datetime.fromisoformat(s.replace("Z", ""))
    except Exception: return None
C = []
for h, G in byh.items():
    if len(G) < 2: continue
    for a, b in itertools.combinations(sorted(G)[:60], 2):
        sa, sb = nd(F[a]["scan"]), nd(F[b]["scan"])
        if sa and sb and sa != sb:
            x, y = dt(sa), dt(sb); d = abs((x - y).total_seconds()) if x and y else None; ph = any(re.search(r"T00:00:00", s) and re.match(r"\d{4}-01-01", s) for s in (sa, sb))
            cls = "placeholder date (Jan 1, 00:00:00)" if ph else "unparsed" if d is None else "whole-hour shift <=24 h (time zone)" if d % 3600 == 0 and d <= 86400 else "<=1 h" if d <= 3600 else "<=1 d" if d <= 86400 else ">1 d"
            C.append(dict(a=a, b=b, sa=sa, sb=sb, fa=F[a]["fmt"], fb=F[b]["fmt"], h=h, cls=cls))
C = pd.DataFrame(C); print("conflicts", len(C), "groups", C.h.nunique()); print(C.cls.value_counts().to_string()); print(C[C.cls == ">1 d"].head(12).to_string()); C.to_csv(f"{P}/results/b4_gc_conflicts.tsv", sep="\t", index=False)
open(f"{P}/results/b4_gc_conflict_groups.txt", "w").write("\n".join(sorted(set(C.h))) + "\n")
exec(open(f"{P}/scripts/gu65_cel_full.py").read().split("def full(b):")[1].split("rng = np.random")[0].join(["def full(b):", ""]))
def get(g):
    u = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{g[:-3]}nnn/{g}/suppl/{requests.utils.quote(names[g])}"
    for k in range(8):
        try:
            r = requests.get(u, headers={"User-Agent": "research-client/1.0"}, timeout=180)
            if r.status_code == 200: return full(zlib.decompress(r.content, 31) if r.content[:2] == b"\x1f\x8b" else r.content)
        except Exception as e: pass
        time.sleep(3 + 3 * k)
    return None
def one(r):
    try:
        x, y = get(r.a), get(r.b)
        if x is None or y is None: return dict(a=r.a, b=r.b, cls=r.cls, err="download")
        if x[:2] != y[:2]: return dict(a=r.a, b=r.b, cls=r.cls, same=0.0, err="dim")
        return dict(a=r.a, b=r.b, cls=r.cls, n=len(x[2]), same=float(np.mean(np.round(x[2], 1) == np.round(y[2], 1))), err="")
    except Exception as e: return dict(a=r.a, b=r.b, cls=r.cls, err=repr(e)[:80])
T = C.sample(60, random_state=20261228)
with ThreadPoolExecutor(4) as ex: O = pd.DataFrame(list(ex.map(one, T.itertuples())))
O.to_csv(f"{P}/results/b4_gc_fullcmp.tsv", sep="\t", index=False); ok = O[O.err == ""]; print("whole-array compared", len(ok), "identical(>=0.999)", int((ok.same >= .999).sum()), "failed", int((O.err != "").sum())); print(O.groupby("cls").same.agg(["size", "min", "mean"]).to_string()); print(O[(O.err != "") | (O.same < .999)].to_string()); print("GCDIAG_DONE")
