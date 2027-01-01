# gf11: tables behind Fig. 6 (tool): example paper, index composition, replay through the tool, query time, most-cited twinned series
import sys, json, re, time, sqlite3, itertools, collections, importlib.util, numpy as np, pandas as pd
P = sys.argv[1]; FD = P + "/results/figdata/"; src = open(P + "/scripts/gu67c_b4_cons.py").read(); cut = src.index("\nrows = []\nfor (a, b), v in tw.items():"); G = {"__name__": "gu67c"}; sys.argv = ["x", P]; exec(compile(src[:cut], "gu67c_head", "exec"), G)
ev, pm, cont, S = G["ev"], G["pm"], G["cont"], G["S"]
sp = importlib.util.spec_from_file_location("geotwin", f"{P}/tool/geotwin.py"); T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T); con = sqlite3.connect(f"{P}/tool/geotwin.sqlite"); c = con.cursor()
g = pd.read_csv(f"{P}/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED")][["ext", "acc"]].drop_duplicates(); g = g[g.acc.isin(ev)]; g = g[[p not in pm(a) for p, a in zip(g.ext, g.acc)]]
L = g.groupby("ext").acc.apply(sorted); L = L[L.map(len) >= 2]; Pp = pd.read_csv(P + "/results/b4c_papers.tsv", sep="\t", dtype={"pmid": str}).set_index("pmid"); A = pd.read_csv(P + "/results/b4c_pairs_annot.tsv", sep="\t"); OV = {(a, b): o for a, b, o in zip(A.g1, A.g2, A.ov)}
print("papers with >=2 series", len(L), "in reference", len(Pp), "common", len(set(L.index) & set(Pp.index)))
def chk(gs, smp):
    mx = 0.0; npair = 0
    for x, y in itertools.combinations(gs, 2):
        sx, sy = smp(x), smp(y)
        if not sx or not sy: continue
        same = set(sx) & set(sy); hx = {h for q, h in sx.items() if h and q not in same}; tw = sum(1 for q, h in sy.items() if h in hx and q not in same)
        if tw and not (set(sx) <= set(sy) or set(sy) <= set(sx)): npair += 1; mx = max(mx, tw / min(len(sx), len(sy)))
    return npair, mx
rows = []
for p in Pp.index:
    gs = L[p]; t0 = time.perf_counter(); n, mx = chk(gs, lambda s: T.samples(c, s)); dt = time.perf_counter() - t0; pl = re.findall(r"(GSE\d+)\|(GSE\d+)", str(Pp.at[p, "pairs"])); rows.append(dict(pmid=p, n=len(gs), ref=bool(Pp.at[p, "N"]), ref_ov=max([OV.get(z, 0) for z in pl], default=0.0), tool=n > 0, tool_pairs=n, tool_ov=min(mx, 1.0), ms=1000 * dt, arrays=sum(len(S[s]) for s in gs)))
Rr = pd.DataFrame(rows); Rr.to_csv(FD + "f6_replay.tsv", sep="\t", index=False); print("replay", len(Rr), "tool", int(Rr.tool.sum()), "ref", int(Rr.ref.sum()), "both", int((Rr.tool & Rr.ref).sum()), "tool only", int((Rr.tool & ~Rr.ref).sum()), "ref only", int((~Rr.tool & Rr.ref).sum()), "| ms median %.2f p95 %.1f max %.0f" % (Rr.ms.median(), Rr.ms.quantile(.95), Rr.ms.max()), "| max abs overlap diff among both %.3f" % (Rr[Rr.tool & Rr.ref].eval("tool_ov - ref_ov").abs().max()))
# example paper
cand = Rr[(Rr.n >= 15) & (Rr.n <= 30)].sort_values("tool_pairs", ascending=False).head(8); print(cand[["pmid", "n", "tool_pairs", "tool_ov", "arrays"]].to_string()); ex = sys.argv[2] if len(sys.argv) > 2 else "33344628"; gs = list(L[ex]); Sm = {s: T.samples(c, s) for s in gs}; pd_ = {s: T.pdat(c, s) for s in gs}
orows = []; drop = {}
for x, y in itertools.combinations(gs, 2):
    sx, sy = Sm[x], Sm[y]; same = set(sx) & set(sy); hx = {}
    for q, h in sx.items():
        if h and q not in same: hx.setdefault(h, []).append(q)
    tw = [(hx[h][0], q) for q, h in sy.items() if h in hx and q not in same]; orows.append(dict(a=x, b=y, na=len(sx), nb=len(sy), same=len(same), twin=len(tw), ov=(len(same) + len(tw)) / min(len(sx), len(sy)), ov_twin=len(tw) / min(len(sx), len(sy))))
    early, late = (x, y) if pd_[x] <= pd_[y] else (y, x)
    for gx, gy in tw: drop[(late, gy if late == y else gx)] = 1
pd.DataFrame(orows).to_csv(FD + "f6a_overlap.tsv", sep="\t", index=False); pd.DataFrame([dict(gse=s, gsm=q, h=h, pdat=pd_[s], drop=int((s, q) in drop)) for s in gs for q, h in Sm[s].items()]).to_csv(FD + "f6b_members.tsv", sep="\t", index=False)
print("example", ex, "series", len(gs), "pairs with twins", sum(r["twin"] > 0 for r in orows), "pairs sharing GSM", sum(r["same"] > 0 for r in orows), "accessions", sum(len(v) for v in Sm.values()), "to drop", len(drop))
# index composition
D = pd.read_sql("select fp.gsm, fp.kind, min(substr(meta.pdat, 1, 4)) y from fp join sg on sg.gsm = fp.gsm left join meta on meta.gse = sg.gse group by fp.gsm", con); D.groupby(["kind", "y"]).size().reset_index(name="n").to_csv(FD + "f6c_index.tsv", sep="\t", index=False); print(D.groupby("kind").size().to_dict(), "year missing", int(D.y.isna().sum()))
# most-cited series that have a twin
cit = g[g.ext.isin(set(Pp.index))].groupby("acc").ext.nunique(); tws = collections.Counter(list(A.g1) + list(A.g2)); co = collections.Counter(s for pl in Pp.pairs.dropna() for s in set(re.findall(r"GSE\d+", pl))); Sa = pd.read_csv(FD + "f1_series_affy.tsv", sep="\t").set_index("gse")
dis = {}
for a, b, d in zip(A.g1, A.g2, A.disease): dis.setdefault(a, collections.Counter())[d] += 1; dis.setdefault(b, collections.Counter())[d] += 1
Tt = pd.DataFrame([dict(gse=s, papers=int(cit.get(s, 0)), partners=tws[s], co_used=co.get(s, 0), n=int(Sa.at[s, "n"]), ndup=int(Sa.at[s, "ndup"]), year=int(Sa.at[s, "year"]), disease=dis[s].most_common(1)[0][0]) for s in tws]).sort_values("papers", ascending=False); Tt.to_csv(FD + "f6f_series.tsv", sep="\t", index=False); print(Tt.head(12).to_string()); print("twinned series", len(Tt), "cited by >=1 paper", int((Tt.papers > 0).sum()), "all series cited", int((cit > 0).sum()), "share of citations going to twinned series %.3f" % (cit[cit.index.isin(set(tws))].sum() / cit.sum())); print("GF11_DONE")
