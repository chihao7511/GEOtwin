#!/usr/bin/env python
"""gu95 C4: within-paper contrast of reported validation performance, overlapping vs clean validation series. usage: P"""
import sys, json, sqlite3, collections, numpy as np, pandas as pd
P = sys.argv[1]; c = sqlite3.connect(f"{P}/tool/geotwin.sqlite"); cache = {}
def S(a):
    if a not in cache: cache[a] = {g: (h, k) for g, h, k in c.execute("SELECT sg.gsm, fp.h, fp.kind FROM sg JOIN fp ON fp.gsm=sg.gsm WHERE sg.gse=?", (a,))}
    return cache[a]
E = [json.loads(l) for l in open(f"{P}/results/c4_extract.jsonl")]; rows = []; ser_rows = []
for x in E:
    T = [a for a in (x.get("training_series") or []) if S(a)]; tg = set(); th = set()
    for a in T: tg |= set(S(a)); th |= {h for h, k in S(a).values()}
    if not T: continue
    for v in x.get("validation") or []:
        a = v.get("series")
        if not a or v.get("role") != "external_validation" or a in T: continue
        s = S(a); kinds = {k for h, k in s.values()}
        if not s: continue
        frac = sum(1 for g, (h, k) in s.items() if g in tg or h in th) / len(s); cls = "overlap" if frac >= .1 else ("clean" if frac == 0 else "mid")
        for m in v.get("metrics") or []:
            try: val = float(m["value"])
            except Exception: continue
            if not .3 <= val <= 1: continue
            ser_rows.append({"pmid": x["pmid"], "task": x.get("task"), "series": a, "frac": frac, "cls": cls, "affy": kinds == {"affy"}, "type": m.get("type"), "time": str(m.get("time")), "what": str(m.get("what")).lower().strip() + "|" + ";".join(f"{k}={m[k]}" for k in sorted(m) if k not in ("type", "time", "what", "value", "series")), "value": val})
R = pd.DataFrame(ser_rows); R.to_csv(f"{P}/results/c4_series_metrics.tsv", sep="\t", index=False)
print("papers extracted", len(E), "with indexed training series and external validation metrics", R.pmid.nunique() if len(R) else 0, "series-metric rows", len(R)); print(R.drop_duplicates(["pmid", "series"]).cls.value_counts().to_dict())
def paper_d(R):
    out = []
    for p, G in R.groupby("pmid"):
        ds = []; fr = []
        for key, K in G.groupby(["type", "time", "what"]):
            o, cl = K[K.cls == "overlap"], K[K.cls == "clean"]
            if len(o) and len(cl): ds.append(o.value.mean() - cl.value.mean()); fr.append(o.frac.mean())
        if ds: out.append({"pmid": p, "task": G.task.iloc[0], "d": float(np.mean(ds)), "nkeys": len(ds), "frac": float(np.mean(fr)), "ov_mean": float(G[G.cls == "overlap"].value.mean()), "clean_mean": float(G[G.cls == "clean"].value.mean())})
    return pd.DataFrame(out)
def read(D, lab):
    if len(D) == 0: print(lab, "no contributing papers"); return
    rng = np.random.default_rng(20261229); b = [D.d.values[rng.integers(0, len(D), len(D))].mean() for _ in range(5000)]; lo, hi = np.percentile(b, [2.5, 97.5]); pos = int((D.d > 0).sum()); neg = int((D.d < 0).sum())
    from scipy.stats import binomtest, spearmanr
    print(f"{lab}: papers {len(D)}; mean d {D.d.mean():+.4f} [{lo:+.4f}, {hi:+.4f}]; median d {D.d.median():+.4f}; positive {pos}, negative {neg}, sign test p={binomtest(pos, pos + neg).pvalue if pos + neg else float('nan'):.3g}; mean reported on overlapping {D.ov_mean.mean():.3f} vs clean {D.clean_mean.mean():.3f}; Spearman d~overlap fraction {spearmanr(D.frac, D.d)[0] if len(D) > 4 else float('nan'):.3f}")
    return len(D), D.d.mean(), lo
A = R[R.affy | (R.cls == "overlap")] if len(R) else R; D = paper_d(A)
if len(sys.argv) > 2 and sys.argv[2] == "count": print("COUNT ONLY: contributing papers (registered definition)", len(D), "| any indexed clean series", len(paper_d(R))); sys.exit()
D.to_csv(f"{P}/results/c4_paper_d.tsv", sep="\t", index=False); r = read(D, "PRIMARY (registered: clean = evaluable Affymetrix series)")
if r: print("VERDICT:", "insufficient sample" if r[0] < 20 else ("higher on overlapping validation series" if r[1] > 0 and r[2] > 0 else "not seen"))
print("== report only"); read(paper_d(R), "clean = any indexed series")
for t in ("prognosis", "diagnosis"): read(D[D.task == t] if len(D) else D, t)
if len(D): read(D[D.frac >= .5], "overlap fraction >= 0.5")
