#!/usr/bin/env python
"""gu81 B9: matrix-value twins. M1 calibration on Affymetrix (precision vs CEL fingerprint), M2 recall vs CEL twin pairs, application to non-CEL arrays, M3 sample for full-matrix check, paper-side incidence. usage: P"""
import sys, json, itertools, collections, numpy as np, pandas as pd
P = sys.argv[1]
def load(fn):
    S = collections.defaultdict(set); gpl = collections.defaultdict(set); idx = collections.defaultdict(set); nf = 0
    for l in open(fn):
        x = json.loads(l)
        if "blocks" not in x: continue
        nf += 1; a = x["gse"]; ok = [False] * len(x["gsm"])
        for key, hs in x["blocks"]:
            for j, h in enumerate(hs):
                if h: idx[(key, h)].add(x["gsm"][j]); ok[j] = True
        for j, s in enumerate(x["gsm"]):
            if ok[j]: S[a].add(s); gpl[a].add(x.get("gpl"))
    return S, gpl, idx, nf
def twins(S, idx):
    in_ser = collections.defaultdict(set)
    for a, G in S.items():
        for g in G: in_ser[g].add(a)
    cnt = collections.Counter(); big = 0
    for k, G in idx.items():
        if len(G) < 2: continue
        G = sorted(G)
        if len(G) > 60: big += 1; G = G[:60]
        for p in itertools.combinations(G, 2): cnt[p] += 1
    sp = [p for p, c in cnt.items() if c >= 3 and not (in_ser[p[0]] & in_ser[p[1]])]; tw = collections.defaultdict(set)
    for a, b in sp:
        for x in in_ser[a]:
            for y in in_ser[b]: tw[tuple(sorted((x, y)))].add((a, b))
    rows = []
    for (a, b), v in tw.items():
        if S[a] <= S[b] or S[b] <= S[a]: continue
        ga = {p for q in v for p in q if p in S[a]}; gb = {p for q in v for p in q if p in S[b]}
        rows.append({"g1": a, "g2": b, "n": len(v), "n1": len(S[a]), "n2": len(S[b]), "ov": min(1, min(len(ga), len(gb)) / min(len(S[a]), len(S[b]))), "ex1": sorted(v)[0][0], "ex2": sorted(v)[0][1]})
    return sp, pd.DataFrame(rows), in_ser, big, cnt
res = {}
# ---- calibration on Affymetrix
SA, gplA, idxA, nfA = load(f"{P}/data/b9_matfp_affy.jsonl"); spA, TA, inA, bigA, cntA = twins(SA, idxA); F = {}
for fn in ("a1_fp.jsonl", "b4_fp.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        x = json.loads(l)
        if "h" in x and x["nu"] >= 50: F[x["gsm"]] = x["h"]
both = [(a, b) for a, b in spA if a in F and b in F]; same = sum(F[a] == F[b] for a, b in both)
res["M1"] = {"affy_series_with_matrix_fp": len(SA), "files": nfA, "matrix_twin_sample_pairs": len(spA), "both_have_cel_fp": len(both), "cel_identical": same, "precision": same / max(len(both), 1), "pass": same / max(len(both), 1) >= .99, "oversized_buckets": bigA}
pd.DataFrame([{"a": a, "b": b, "cel_same": F[a] == F[b], "blocks": cntA[(a, b)]} for a, b in both]).to_csv(f"{P}/results/b9_m1_pairs.tsv", sep="\t", index=False)
A1 = pd.read_csv(f"{P}/results/a1_twin_series_pairs.tsv", sep="\t"); mt = set(map(frozenset, zip(TA.g1, TA.g2))) if len(TA) else set(); A1["both_mat"] = [(a in SA) and (b in SA) for a, b in zip(A1.g1, A1.g2)]; A1["hit"] = [frozenset((a, b)) in mt for a, b in zip(A1.g1, A1.g2)]
E1 = A1[A1.both_mat]; res["M2"] = {"cel_twin_series_pairs": len(A1), "both_series_have_matrix_fp": len(E1), "recovered": int(E1.hit.sum()), "recall_series_pair": float(E1.hit.mean()), "recall_ov50": float(E1[E1.ov >= .5].hit.mean()), "n_ov50": int((E1.ov >= .5).sum())}
byh = collections.defaultdict(list); inS = set(g for a in SA for g in SA[a])
for g, h in F.items():
    if g in inS: byh[h].append(g)
ct = [(a, b) for G in byh.values() if len(G) > 1 for a, b in itertools.combinations(sorted(G)[:60], 2) if not (inA[a] & inA[b])]; sset = set(spA); res["M2"]["cel_twin_sample_pairs_in_matrices"] = len(ct); res["M2"]["recall_sample_pair"] = sum(p in sset for p in ct) / max(len(ct), 1)
TA.to_csv(f"{P}/results/b9_affy_matrix_pairs.tsv", sep="\t", index=False)
# ---- application set
SN, gplN, idxN, nfN = load(f"{P}/data/b9_matfp_noncel.jsonl"); spN, TN, inN, bigN, cntN = twins(SN, idxN)
TN["gpl1"] = [";".join(sorted(str(z) for z in gplN[a])) for a in TN.g1] if len(TN) else []; TN["gpl2"] = [";".join(sorted(str(z) for z in gplN[a])) for a in TN.g2] if len(TN) else []
TN.to_csv(f"{P}/results/b9_noncel_twin_series_pairs.tsv", sep="\t", index=False); allser = [l.strip() for l in open(f"{P}/data/b9_noncel_series.txt")]
res["application"] = {"series_listed": len(allser), "series_with_matrix_fp": len(SN), "files": nfN, "samples": len(inN), "matrix_twin_sample_pairs": len(spN), "samples_with_cross_series_copy": len({g for p in spN for g in p}), "twin_series_pairs": len(TN), "ov50": int((TN.ov >= .5).sum()) if len(TN) else 0, "series_involved": len(set(TN.g1) | set(TN.g2)) if len(TN) else 0, "oversized_buckets": bigN,
    "pairs_by_platform": collections.Counter(TN.gpl1 + "|" + TN.gpl2).most_common(15) if len(TN) else [], "cross_platform_pairs": int((TN.gpl1 != TN.gpl2).sum()) if len(TN) else 0}
rng = np.random.default_rng(20261228); c = sorted(spN); pick = [c[i] for i in rng.choice(len(c), min(60, len(c)), replace=False)] if c else []
pd.DataFrame([{"a": a, "b": b, "sa": sorted(inN[a])[0], "sb": sorted(inN[b])[0], "blocks": cntN[(a, b)]} for a, b in pick]).to_csv(f"{P}/results/b9_m3_sample.tsv", sep="\t", index=False)
# ---- paper side (validation-type papers)
I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
pm = lambda a: set(str(p) for p in ((I.get(a) or {}).get("pmids") or [])); val = set(str(json.loads(l)["pmid"]) for l in open(f"{P}/data/epmc_validation_genre.jsonl"))
g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED") & g.ext.isin(val)][["ext", "acc"]].drop_duplicates()
def paper(S, T, lab):
    TP = {(r.g1, r.g2): r.ov for r in T.itertuples()} if len(T) else {}; h = g[g.acc.isin(set(S))]; h = h[[p not in pm(a) for p, a in zip(h.ext, h.acc)]]; rows = []
    for p, L in h.groupby("ext").acc.apply(sorted).items():
        if len(L) < 2: continue
        q = [z for z in itertools.combinations(L, 2) if not (S[z[0]] <= S[z[1]] or S[z[1]] <= S[z[0]])]
        if not q: continue
        k = [z for z in q if z in TP]; rows.append({"pmid": p, "n": len(L), "N": bool(k), "ov50": any(TP[z] >= .5 for z in k), "pairs": ";".join("|".join(z) for z in k)})
    D = pd.DataFrame(rows); D.to_csv(f"{P}/results/b9_papers_{lab}.tsv", sep="\t", index=False)
    return {"papers": len(D), "with_twin_pair": int(D.N.sum()), "rate": float(D.N.mean()), "ov50_rate": float(D.ov50.mean())}
res["papers_noncel"] = paper(SN, TN, "noncel"); res["papers_affy_matrix_method"] = paper(SA, TA, "affy_matrix"); r = res["papers_noncel"]["rate"]
res["B9"] = {"rate": r, "verdict": "not limited to Affymetrix" if r >= .05 else ("not found at comparable scale" if r < .02 else "report only"), "recall_adjusted_rate_illustrative": r / max(res["M2"]["recall_series_pair"], 1e-9)}
json.dump(res, open(f"{P}/results/b9_summary.json", "w"), indent=1, default=str); print(json.dumps(res, indent=1, default=str))
