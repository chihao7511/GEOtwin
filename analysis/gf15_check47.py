import sys, re, sqlite3, itertools, collections, pandas as pd
P = sys.argv[1]; Rr = pd.read_csv(P + "/results/figdata/f6_replay.tsv", sep="\t", dtype={"pmid": str}); only = Rr[Rr.tool & ~Rr.ref]; BAD = set(open(P + "/results/b4_gc_conflict_groups.txt").read().split()); con = sqlite3.connect(P + "/tool/geotwin.sqlite"); c = con.cursor()
g = pd.read_csv(P + "/data/geo.csv", dtype=str); g.columns = ["acc", "pmcid", "ext", "src"]; g = g[g.acc.str.fullmatch(r"GSE\d+") & (g.src == "MED") & g.ext.isin(set(only.pmid))][["ext", "acc"]].drop_duplicates(); S = pd.read_csv(P + "/results/figdata/f1_series_affy.tsv", sep="\t"); ev = set(S.gse); g = g[g.acc.isin(ev)]
def smp(s): return dict(c.execute("SELECT sg.gsm, fp.h FROM sg LEFT JOIN fp ON fp.gsm=sg.gsm WHERE sg.gse=?", (s,)))
def ser(q): return {s for (s,) in c.execute("SELECT gse FROM sg WHERE gsm=?", (q,))} & ev
cnt = collections.Counter(); ex = []
for p, L in g.groupby("ext").acc.apply(sorted).items():
    cause = set()
    for x, y in itertools.combinations(L, 2):
        sx, sy = smp(x), smp(y); same = set(sx) & set(sy); hx = {}
        for q, h in sx.items():
            if h and q not in same: hx.setdefault(h, []).append(q)
        tw = [(a, q, h) for q, h in sy.items() if h in hx and q not in same for a in hx[h]]
        if tw and not (set(sx) <= set(sy) or set(sy) <= set(sx)):
            for a, b, h in tw: cause.add("conflict" if h[1:] in BAD else ("cooccur" if ser(a) & ser(b) else "other"))
    k = "other" if "other" in cause else ("+".join(sorted(cause))); cnt[k] += 1
    if k == "other" and len(ex) < 4: ex.append((p, L[:6]))
print(dict(cnt), ex)
