#!/usr/bin/env python
"""gu32: A1 readout. gates G-a, G-c; A1 rate; report-only breakdowns; writes pairs for G-b and papers for A2."""
import sys, json, itertools, collections, numpy as np, pandas as pd
P = sys.argv[1]; fl = {}
for l in open(f"{P}/data/a1_filelist.jsonl"): x = json.loads(l); fl[x["gse"]] = x
F = {}
for l in open(f"{P}/data/a1_fp.jsonl"):
    x = json.loads(l)
    if "h" in x and x["nu"] >= 50: F[x["gsm"]] = x
ser = [l.strip() for l in open(f"{P}/data/a1_series.txt")]; S = {}; ev = set()
for a in ser:
    c = set(q[0] for q in fl.get(a, {}).get("cel", [])); S[a] = {g for g in c if g in F}
    if c and len(S[a]) >= .8 * len(c): ev.add(a)
res = {"series": len(ser), "evaluable": len(ev), "Ga": len(ev) / len(ser), "gsm_fp": len(F)}
byh = collections.defaultdict(list)
for g, x in F.items(): byh[x["h"]].append(g)
in_ser = collections.defaultdict(set)
for a in ev:
    for g in S[a]: in_ser[g].add(a)
tw = collections.defaultdict(set); npair = ndiff = nboth = 0; pairs = []
import re
def nd(s):
    if not s: return None
    m = re.match(r"(\d\d)/(\d\d)/(\d{2,4}) (.*)", s)
    if m: y = int(m.group(3)); y = y if y > 99 else (1900 + y if y > 80 else 2000 + y); return f"{y}-{m.group(1)}-{m.group(2)}T{m.group(4)}"
    return s
for h, G in byh.items():
    if len(G) < 2: continue
    for a, b in itertools.combinations(sorted(G)[:60], 2):
        npair += 1; sa, sb = nd(F[a]["scan"]), nd(F[b]["scan"])
        if sa and sb: nboth += 1; ndiff += sa != sb
        if in_ser[a] & in_ser[b]: continue
        for x in in_ser[a]:
            for y in in_ser[b]: tw[tuple(sorted((x, y)))].add((a, b))
res["fingerprint_pairs"] = npair; res["Gc"] = {"both_scan": nboth, "diff_scan": ndiff, "rate": ndiff / max(nboth, 1)}
cont = lambda a, b: S[a] <= S[b] or S[b] <= S[a]
I = {}
for l in open(f"{P}/data/gse_info.jsonl"):
    x = json.loads(l)
    if x["gse"] in ev: I[x["gse"]] = x
rows = [{"g1": a, "g2": b, "n": len(v), "n1": len(S[a]), "n2": len(S[b]), "ov": min(1, min(len({p for q in v for p in q if p in S[a]}), len({p for q in v for p in q if p in S[b]})) / min(len(S[a]), len(S[b]))), "same_pmid": bool(set(I[a]["pmids"]) & set(I[b]["pmids"])), "ex1": sorted(v)[0][0], "ex2": sorted(v)[0][1]} for (a, b), v in tw.items() if not cont(a, b)]
T = pd.DataFrame(rows); T.to_csv(f"{P}/results/a1_twin_series_pairs.tsv", sep="\t", index=False); TP = {(r.g1, r.g2): r.ov for r in T.itertuples()}
C = pd.read_csv(f"{P}/data/a1_cites.tsv", sep="\t", dtype=str); yr = {}
for l in open(f"{P}/data/epmc_validation_genre.jsonl"):
    x = json.loads(l); yr[str(x["pmid"])] = (int(x["pubYear"] or 0), x["pmcid"], x["title"], x["journalTitle"])
rows = []
for p, L in C[C.acc.isin(ev)].groupby("ext").acc.apply(sorted).items():
    q = [z for z in itertools.combinations(L, 2) if not cont(*z)]
    if not q: continue
    h = [z for z in q if z in TP]; sh = any(S[a] & S[b] for a, b in q); rows.append({"pmid": p, "n": len(L), "N": bool(h), "ov50": any(TP[z] >= .5 for z in h), "shared_gsm": sh, "year": yr[p][0], "pmcid": yr[p][1], "journal": yr[p][3], "title": yr[p][2], "pairs": ";".join("|".join(z) for z in h)})
D = pd.DataFrame(rows); D.to_csv(f"{P}/results/a1_papers.tsv", sep="\t", index=False)
top = collections.Counter(z for s in D.pairs[D.N] for z in s.split(";")); t5 = {z for z, _ in top.most_common(5)}; rest = sum(any(z not in t5 for z in s.split(";")) for s in D.pairs[D.N])
res["A1"] = {"N": int(D.N.sum()), "D": len(D), "rate": float(D.N.mean()), "ov50": int(D.ov50.sum()), "without_top5_pairs": rest, "rate_without_top5": rest / len(D), "shared_gsm_papers": int(D.shared_gsm.sum()), "N_or_shared": int((D.N | D.shared_gsm).sum())}
res["pairs"] = {"twin_series_pairs": len(T), "ov50": int((T.ov >= .5).sum()), "same_pmid": int(T.same_pmid.sum()), "twinned_gsm": len({g for v in tw.values() for q in v for g in q})}
U = pd.read_csv(f"{P}/results/u3_papers.tsv", sep="\t", dtype={"pmid": str}); U = U[U.val]; al = set(U.pmid) | set(D.pmid); nn = set(U.pmid[U.N]) | set(D.pmid[D.N]); res["combined"] = {"N": len(nn), "D": len(al), "rate": len(nn) / len(al)}
res["by_year"] = {int(y): [int(x.N.sum()), len(x), round(x.N.mean(), 4)] for y, x in D.groupby("year")}; res["gates"] = {"Ga": res["Ga"] >= .8, "Gc": res["Gc"]["rate"] <= .01}; res["A1_pass"] = res["A1"]["rate"] >= .05
json.dump(res, open(f"{P}/results/a1_summary.json", "w"), indent=1); print(json.dumps(res, indent=1)); print("top", top.most_common(20)); print("A1_DONE")
