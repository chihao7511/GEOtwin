#!/usr/bin/env python
"""gu72 B5: tool checks (report only). (1) fingerprints recomputed from whole local CEL files vs index;
(2) replay of all 8,895 validation-genre papers through the tool's pairwise logic, timing and agreement with A1;
(3) A2 60 papers: tool max overlap vs the manually recorded one."""
import sys, os, glob, time, json, sqlite3, itertools, random, importlib.util, pandas as pd, numpy as np
P = sys.argv[1]; sp = importlib.util.spec_from_file_location("geotwin", f"{P}/tool/geotwin.py"); T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T)
db = f"{P}/tool/geotwin.sqlite"; c = sqlite3.connect(db).cursor(); res = {"index": {k: c.execute(q).fetchone()[0] for k, q in (("samples", "SELECT count(*) FROM fp"), ("arrays", "SELECT count(*) FROM fp WHERE kind='affy'"), ("series", "SELECT count(DISTINCT gse) FROM sg"))}, "db_mb": round(os.path.getsize(db) / 1e6, 1)}
# (1) whole-file fingerprints
F = sorted(glob.glob(f"{P}/data/celfull/*.cel.gz")); random.seed(20261225); F = random.sample(F, min(100, len(F))); t0 = time.time(); ok = bad = miss = 0
for f in F:
    g = os.path.basename(f).split(".")[0]; r = c.execute("SELECT h FROM fp WHERE gsm=?", (g,)).fetchone(); h = T.fingerprint(f)
    if r is None or r[0] is None: miss += 1
    elif h is not None and r[0] == "A" + h: ok += 1
    else: bad += 1
res["whole_file_fp"] = {"files": len(F), "match": ok, "mismatch": bad, "not_in_index": miss, "seconds": round(time.time() - t0, 1)}
# (2) replay
C = pd.read_csv(f"{P}/data/a1_cites.tsv", sep="\t", dtype=str); L = C.groupby("ext").acc.apply(lambda s: sorted(set(s))); A1 = pd.read_csv(f"{P}/results/a1_papers.tsv", sep="\t", dtype={"pmid": str}).set_index("pmid"); cache = {}
def smp(g):
    if g not in cache: cache[g] = T.samples(c, g)
    return cache[g]
def chk(gs):
    mx = 0.0; flag = False; npair = 0
    for x, y in itertools.combinations(gs, 2):
        sx, sy = smp(x), smp(y)
        if not sx or not sy: continue
        same = set(sx) & set(sy); hx = {h for g, h in sx.items() if h and g not in same}; tw = sum(1 for g, h in sy.items() if h in hx and g not in same)
        if tw and not (set(sx) <= set(sy) or set(sy) <= set(sx)): flag = True; npair += 1; mx = max(mx, tw / min(len(sx), len(sy)))
    return flag, npair, mx
t0 = time.time(); R = {p: chk(gs) for p, gs in L.items() if p in A1.index}; dt = time.time() - t0; f = pd.Series({p: v[0] for p, v in R.items()}); a = A1.N.reindex(f.index).astype(bool)
res["replay"] = {"papers": len(f), "seconds": round(dt, 1), "ms_per_paper": round(1000 * dt / len(f), 2), "tool_flagged": int(f.sum()), "a1_flagged": int(a.sum()), "both": int((f & a).sum()), "tool_only": int((f & ~a).sum()), "a1_only": int((~f & a).sum())}
# (3) A2 manual records
M = pd.read_csv(f"{P}/results/a2_manual60.tsv", sep="\t", dtype={"pmid": str}); M["tool_ov"] = [R.get(p, (False, 0, 0.0))[2] for p in M.pmid]; M["tool_flag"] = [R.get(p, (False, 0, 0.0))[0] for p in M.pmid]
res["a2"] = {"papers": len(M), "tool_flagged": int(M.tool_flag.sum()), "max_abs_diff_overlap": float((M.tool_ov.clip(upper=1) - M.max_ov.astype(float).clip(upper=1)).abs().max()), "n_diff_gt_0.05": int(((M.tool_ov.clip(upper=1) - M.max_ov.astype(float).clip(upper=1)).abs() > .05).sum())}
# CLI timing on one real paper
import subprocess; p0 = M.pmid[0]; t0 = time.time(); subprocess.run([sys.executable, f"{P}/tool/geotwin.py", "check", "--db", db] + list(L[p0]), capture_output=True); res["cli_one_paper_seconds"] = round(time.time() - t0, 2); res["cli_example"] = list(L[p0])
json.dump(res, open(f"{P}/results/b5_summary.json", "w"), indent=1); print(json.dumps(res, indent=1)); print("B5_DONE")
