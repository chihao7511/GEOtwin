#!/usr/bin/env python
"""gu87 B10: raw-file twins on non-CEL array series. Gate R2 (within-series identical), twin pairs, sample for gate R1, paper-side incidence. usage: P"""
import sys, re, json, itertools, collections, numpy as np, pandas as pd
P = sys.argv[1]; I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
FP = collections.defaultdict(dict); nrec = nval = 0; errs = collections.Counter(); META = {}
for l in open(f"{P}/data/b10_fp.jsonl"):
    x = json.loads(l); nrec += 1
    if "h" in x and x["nu"] >= 50: FP[x["gsm"]][x["f"]] = x["h"]; nval += 1; META[(x["gsm"], x["h"])] = x
    else: errs[x.get("err", "lowdiv")[:20]] += 1
def ext(f):
    m = re.search(r"\.([A-Za-z0-9]+)(\.gz)?$", f); return m.group(1).lower() if m else "?"
SF = {}; typ = {}; nfiles = {}
for l in open(f"{P}/data/b10_filelist.jsonl"):
    x = json.loads(l)
    if not x.get("files"): continue
    g = collections.defaultdict(list)
    for gsm, f, sz in x["files"]:
        if ext(f) not in ("jpg", "tif", "xml", "png", "pdf", "bmp"): g[gsm].append(f)
    if not g: continue
    SF[x["gse"]] = set(g); typ[x["gse"]] = collections.Counter(ext(f) for L in g.values() for f in L).most_common(1)[0][0]
SM = collections.defaultdict(set)
for l in open(f"{P}/data/b9_matfp_noncel.jsonl"):
    x = json.loads(l)
    for s in x.get("gsm", []): SM[x["gse"]].add(s)
res = {"fp_records": nrec, "fp_valid": nval, "errors": errs.most_common(8), "series_with_sample_files": len(SF)}
# ---- gate R2: within-series identical fingerprints, by main file type
def within(a):
    c = collections.Counter(h for g in SF[a] for h in set(FP.get(g, {}).values())); d = {h for h, n in c.items() if n > 1}
    v = [g for g in SF[a] if FP.get(g)]; return len(v), sum(1 for g in v if set(FP[g].values()) & d)
r2 = collections.defaultdict(lambda: [0, 0]); ws = {}
for a in SF:
    n, k = within(a); ws[a] = (n, k); r2[typ[a]][0] += n; r2[typ[a]][1] += k
res["R2_by_type"] = {t: {"samples": v[0], "with_within_series_copy": v[1], "rate": v[1] / max(v[0], 1)} for t, v in sorted(r2.items(), key=lambda z: -z[1][0])}
bad = {t for t, v in r2.items() if v[0] and v[1] / v[0] >= .01}; res["R2_dropped_types"] = sorted(bad)
def analyse(SFk, lab):
    S = {}; ev = set()
    for a, G in SFk.items():
        S[a] = {g for g in G if FP.get(g)}; n = max(I.get(a, {}).get("n", 0) or 0, len(SM.get(a, ())), 1)
        if len(G) >= .8 * n and len(S[a]) >= .8 * len(G) and len(S[a]) >= 2: ev.add(a)
    in_ser = collections.defaultdict(set)
    for a in ev:
        for g in S[a]: in_ser[g].add(a)
    full = collections.defaultdict(set)
    for a, G in SM.items():
        for g in G: full[g].add(a)
    byh = collections.defaultdict(set)
    for g in in_ser:
        for h in FP[g].values(): byh[h].add(g)
    sp = set(); tw = collections.defaultdict(set); grp = []
    for h, G in byh.items():
        if len(G) < 2: continue
        G = sorted(G); grp.append(len(G))
        for a, b in itertools.combinations(G[:60], 2):
            if (in_ser[a] | full[a]) & (in_ser[b] | full[b]): continue
            sp.add((a, b, h))
            for x in in_ser[a]:
                for y in in_ser[b]: tw[tuple(sorted((x, y)))].add((a, b))
    rows = []
    for (a, b), v in tw.items():
        if S[a] <= S[b] or S[b] <= S[a]: continue
        ga = {p for q in v for p in q if p in S[a]}; gb = {p for q in v for p in q if p in S[b]}
        rows.append({"g1": a, "g2": b, "n": len(v), "n1": len(S[a]), "n2": len(S[b]), "ov": min(1, min(len(ga), len(gb)) / min(len(S[a]), len(S[b]))), "t1": typ[a], "t2": typ[b], "gpl1": I.get(a, {}).get("gpl"), "gpl2": I.get(b, {}).get("gpl"), "y1": str(I.get(a, {}).get("pdat"))[:4], "y2": str(I.get(b, {}).get("pdat"))[:4], "ex1": sorted(v)[0][0], "ex2": sorted(v)[0][1]})
    T = pd.DataFrame(rows); T.to_csv(f"{P}/results/b10_twin_series_pairs_{lab}.tsv", sep="\t", index=False); dup = {g for a, b, h in sp for g in (a, b)}
    out = {"evaluable_series": len(ev), "samples": len(in_ser), "samples_with_cross_series_copy": len(dup), "sample_rate": len(dup) / max(len(in_ser), 1), "twin_sample_pairs": len({(a, b) for a, b, h in sp}), "twin_series_pairs": len(T), "ov50": int((T.ov >= .5).sum()) if len(T) else 0, "series_involved": len(set(T.g1) | set(T.g2)) if len(T) else 0,
           "pairs_by_type": collections.Counter(T.t1 + "|" + T.t2).most_common(8) if len(T) else [], "evaluable_by_type": collections.Counter(typ[a] for a in ev).most_common(8)}
    bc = [(META[(a, h)].get("featureextractor_barcode"), META[(b, h)].get("featureextractor_barcode")) for a, b, h in sp if (a, h) in META and (b, h) in META]; bc = [z for z in bc if z[0] and z[1]]
    out["agilent_barcode"] = {"pairs_with_both": len(bc), "same": sum(x == y for x, y in bc)}
    val = set(str(json.loads(l)["pmid"]) for l in open(f"{P}/data/epmc_validation_genre.jsonl")); pm = lambda a: set(str(p) for p in ((I.get(a) or {}).get("pmids") or []))
    g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED") & g.ext.isin(val) & g.acc.isin(ev)][["ext", "acc"]].drop_duplicates(); g = g[[p not in pm(a) for p, a in zip(g.ext, g.acc)]]
    TP = {(r.g1, r.g2): r.ov for r in T.itertuples()} if len(T) else {}; pr = []
    for p, L in g.groupby("ext").acc.apply(sorted).items():
        if len(L) < 2: continue
        q = [z for z in itertools.combinations(L, 2) if not (S[z[0]] <= S[z[1]] or S[z[1]] <= S[z[0]])]
        if not q: continue
        k = [z for z in q if z in TP]; pr.append({"pmid": p, "n": len(L), "N": bool(k), "ov50": any(TP[z] >= .5 for z in k), "pairs": ";".join("|".join(z) for z in k)})
    D = pd.DataFrame(pr); D.to_csv(f"{P}/results/b10_papers_{lab}.tsv", sep="\t", index=False)
    out["papers"] = {"papers": len(D), "with_twin_pair": int(D.N.sum()) if len(D) else 0, "rate": float(D.N.mean()) if len(D) else None, "ov50_rate": float(D.ov50.mean()) if len(D) else None}
    return out, sorted(sp)
res["all_types"], spall = analyse(SF, "all"); keep = {a: G for a, G in SF.items() if typ[a] not in bad}; res["after_R2"], sp = analyse(keep, "r2")
r = res["after_R2"]["papers"]["rate"]; res["B10"] = {"rate": r, "verdict": None if r is None else ("not limited to Affymetrix" if r >= .05 else ("clearly rarer than on Affymetrix at the raw-file level" if r < .02 else "report only"))}
rng = np.random.default_rng(20261229); up = sorted({(a, b): h for a, b, h in sp}.items()); pick = [up[i] for i in rng.choice(len(up), min(60, len(up)), replace=False)] if up else []
def fname(g, h): return [f for f, hh in FP[g].items() if hh == h][0]
pd.DataFrame([{"a": a, "b": b, "fa": fname(a, h), "fb": fname(b, h)} for (a, b), h in pick]).to_csv(f"{P}/results/b10_r1_sample.tsv", sep="\t", index=False)
rng2 = np.random.default_rng(20261230); ua = sorted({(a, b): h for a, b, h in spall}.items()); pk = [ua[i] for i in rng2.choice(len(ua), 60, replace=False)]; pd.DataFrame([{"a": a, "b": b, "fa": fname(a, h), "fb": fname(b, h)} for (a, b), h in pk]).to_csv(f"{P}/results/b10_r1_sample_all.tsv", sep="\t", index=False)
json.dump(res, open(f"{P}/results/b10_summary.json", "w"), indent=1, default=str); print(json.dumps(res, indent=1, default=str))
