#!/usr/bin/env python
"""gu67 B4: archive-wide Affymetrix fingerprint readout. Gates, archive-side rates by year, twin series pairs, paper-side incidence (all papers / validation-type). usage: P"""
import sys, json, re, itertools, collections, numpy as np, pandas as pd
P = sys.argv[1]; fl = {}; F = {}
for fn in ("a1_filelist.jsonl", "b4_filelist.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "cel" in x or x["gse"] not in fl: fl[x["gse"]] = x
nall = nerr = 0
for fn in ("a1_fp.jsonl", "b4_fp.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l); nall += 1
        if "h" in x and x["nu"] >= 50: F[x["gsm"]] = x
        elif "h" not in x: nerr += 1
M = {}
for l in open(f"{P}/data/b4_series_all.jsonl"): x = json.loads(l); M[x["gse"]] = x
I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
a1 = [l.strip() for l in open(f"{P}/data/a1_series.txt")]; ser = sorted(set(a1) | set(M)); S = {}; ev = set(); ncel = 0
for a in ser:
    c = set(q[0] for q in fl.get(a, {}).get("cel", [])); ncel += len(c); S[a] = {g for g in c if g in F}
    if c and len(S[a]) >= .8 * len(c): ev.add(a)
def year(a):
    d = (M.get(a) or {}).get("pdat") or (I.get(a) or {}).get("pdat") or ""; m = re.match(r"(\d{4})", str(d)); return int(m.group(1)) if m else 0
def pm(a): return set(str(p) for p in ((M.get(a) or {}).get("pmids") or [])) | set(str(p) for p in ((I.get(a) or {}).get("pmids") or []))
res = {"series_enumerated": len(ser), "with_cel_list": sum(1 for a in ser if fl.get(a, {}).get("cel")), "evaluable": len(ev), "fp_records": nall, "fp_valid": len(F), "fp_failed": nerr}
in_ser = collections.defaultdict(set)
for a in ev:
    for g in S[a]: in_ser[g].add(a)
G0 = {g for g in F if in_ser[g]}; byh = collections.defaultdict(list)
BAD = set(open(f"{P}/results/b4_gc_conflict_groups.txt").read().split())
for g in G0:
    if F[g]["h"] not in BAD: byh[F[g]["h"]].append(g)
def nd(s):
    if not s: return None
    m = re.match(r"(\d\d)/(\d\d)/(\d{2,4}) (.*)", s)
    if m: y = int(m.group(3)); y = y if y > 99 else (1900 + y if y > 80 else 2000 + y); return f"{y}-{m.group(1)}-{m.group(2)}T{m.group(4)}"
    return s
tw = collections.defaultdict(set); npair = nboth = ndiff = 0; dupg = set(); grp = []; cand = []
for h, G in byh.items():
    if len(G) < 2: continue
    G = sorted(G); grp.append(len(G))
    for a, b in itertools.combinations(G[:60], 2):
        npair += 1; sa, sb = nd(F[a]["scan"]), nd(F[b]["scan"])
        if sa and sb: nboth += 1; ndiff += sa != sb
        if in_ser[a] & in_ser[b]: continue
        dupg.add(a); dupg.add(b); cand.append((a, b))
        for x in in_ser[a]:
            for y in in_ser[b]: tw[tuple(sorted((x, y)))].add((a, b))
cont = lambda a, b: S[a] <= S[b] or S[b] <= S[a]
res["Gc"] = {"pairs": npair, "both_scan": nboth, "diff_scan": ndiff, "rate": ndiff / max(nboth, 1)}
res["arrays"] = {"in_evaluable_series": len(G0), "with_cross_series_copy": len(dupg), "rate": len(dupg) / len(G0), "identical_groups": len(grp), "arrays_in_identical_groups": int(sum(grp)), "max_group": int(max(grp))}
gy = {g: min(year(a) for a in in_ser[g]) for g in G0}; yy = collections.Counter(gy.values()); yd = collections.Counter(gy[g] for g in dupg)
res["arrays_by_first_year"] = {int(y): [yd[y], yy[y], round(yd[y] / yy[y], 4)] for y in sorted(yy) if y}
rows = []
for (a, b), v in tw.items():
    if cont(a, b): continue
    ga = {p for q in v for p in q if p in S[a]}; gb = {p for q in v for p in q if p in S[b]}
    rows.append({"g1": a, "g2": b, "n": len(v), "n1": len(S[a]), "n2": len(S[b]), "ov": min(1, min(len(ga), len(gb)) / min(len(S[a]), len(S[b]))), "same_pmid": bool(pm(a) & pm(b)), "y1": year(a), "y2": year(b), "ex1": sorted(v)[0][0], "ex2": sorted(v)[0][1]})
T = pd.DataFrame(rows); T.to_csv(f"{P}/results/b4c_twin_series_pairs.tsv", sep="\t", index=False); TP = {(r.g1, r.g2): r.ov for r in T.itertuples()}
res["pairs"] = {"twin_series_pairs": len(T), "ov50": int((T.ov >= .5).sum()), "ov90": int((T.ov >= .9).sum()), "same_pmid": int(T.same_pmid.sum()), "series_involved": len(set(T.g1) | set(T.g2)), "series_involved_share": len(set(T.g1) | set(T.g2)) / len(ev), "median_year_gap": float((T.y1 - T.y2).abs().median())}
old = set()
try:
    gb = pd.read_csv(f"{P}/results/a1_gb.tsv", sep="\t"); old = set(map(frozenset, zip(gb.a, gb.b)))
except Exception: pass
rng = np.random.default_rng(20261225); cand = sorted(set(c for c in cand if frozenset(c) not in old)); pick = [cand[i] for i in rng.choice(len(cand), 60, replace=False)]
names = {}
for x in fl.values():
    for g, f, z in x.get("cel", []): names.setdefault(g, f)
pd.DataFrame([{"a": a, "b": b, "fa": names[a], "fb": names[b]} for a, b in pick]).to_csv(f"{P}/results/b4c_gb_pairs.tsv", sep="\t", index=False)
g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED")][["ext", "acc"]].drop_duplicates(); g = g[g.acc.isin(ev)]
g = g[[p not in pm(a) for p, a in zip(g.ext, g.acc)]]; val = set(str(json.loads(l)["pmid"]) for l in open(f"{P}/data/epmc_validation_genre.jsonl")); a1s = set(a1)
rows = []
for p, L in g.groupby("ext").acc.apply(sorted).items():
    if len(L) < 2: continue
    q = [z for z in itertools.combinations(L, 2) if not cont(*z)]
    if not q: continue
    h = [z for z in q if z in TP]; rows.append({"pmid": p, "n": len(L), "N": bool(h), "ov50": any(TP[z] >= .5 for z in h), "val": p in val, "pairs": ";".join("|".join(z) for z in h)})
D = pd.DataFrame(rows); D.to_csv(f"{P}/results/b4c_papers.tsv", sep="\t", index=False)
def rt(x): return {"N": int(x.N.sum()), "D": len(x), "rate": float(x.N.mean()), "ov50_rate": float(x.ov50.mean())}
res["papers_all"] = rt(D); res["papers_validation"] = rt(D[D.val]); res["papers_non_validation"] = rt(D[~D.val])
A1 = pd.read_csv(f"{P}/results/a1_papers.tsv", sep="\t", dtype={"pmid": str}); m = D.merge(A1[["pmid", "N"]], on="pmid", suffixes=("", "_a1")); res["a1_recheck"] = {"papers_in_both": len(m), "a1_N": int(m.N_a1.sum()), "full_index_N": int(m.N.sum()), "a1_N_lost": int((m.N_a1 & ~m.N).sum()), "gained": int((~m.N_a1 & m.N).sum())}
top = collections.Counter(z for s in D.pairs[D.N] for z in s.split(";")); res["top_pairs_all_papers"] = top.most_common(15)
res["gates"] = {"Gc": res["Gc"]["rate"] <= .01}; res["all_papers_pass"] = res["papers_all"]["rate"] >= .05
json.dump(res, open(f"{P}/results/b4c_summary.json", "w"), indent=1); print(json.dumps(res, indent=1)); print("B4_DONE")
