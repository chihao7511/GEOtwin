# gf03: bootstrap intervals for the published-model recomputation (same code as gu71 / gu71b, intervals only) and array membership of three ulcerative colitis series
import sys, re, json, sqlite3, numpy as np, pandas as pd
P = sys.argv[1]; src = open(P + "/scripts/gu71_b8.py").read()
a1 = 'f2 = lambda m: (auc(s[m & k], yy[m & k]), int((m & k).sum()), int(yy[m & k].sum()))'; a2 = 'f2 = lambda m: (cidx(s[m & k].values, t[m & k], e[m & k]), int((m & k).sum()), int(e[m & k].sum()))'; a3 = 'new=round(c[0], 3) if c[0] == c[0] else None, missing=",".join(miss)))'
for a in (a1, a2, a3): assert src.count(a) == 1, a
src = src.replace(a1, a1 + '; bsf = lambda m, ix: auc(s[m].values[ix], yy[m][ix])').replace(a2, a2 + '; bsf = lambda m, ix: cidx(s[m].values[ix], t[m][ix], e[m][ix])').replace(a3, 'new=round(c[0], 3) if c[0] == c[0] else None, **boot(bsf, dup & k, "dup"), **boot(bsf, (~dup) & k, "new"), missing=",".join(miss)))')
src = src.replace('def run(', '''RNG = np.random.default_rng(20261230)
def boot(fn, m, tag, B=2000):
    n = int(m.sum())
    if n < 10: return {}
    v = [fn(m, RNG.integers(0, n, n)) for _ in range(B)]; v = [x for x in v if x == x]
    if len(v) < 0.9 * B: return {}
    lo, hi = np.percentile(v, [2.5, 97.5]); return {"lo_" + tag: round(float(lo), 3), "hi_" + tag: round(float(hi), 3)}
def run(''', 1)
src = src[:src.index('T = pd.DataFrame(O); T.to_csv')]
g = {"__name__": "__main__"}; exec(compile(src, "gu71_patched", "exec"), g); T = pd.DataFrame(g["O"])
s2 = open(P + "/scripts/gu71b_b8_brca.py").read(); s2 = s2[:s2.index('print("missing genes"')]; g2 = {"__name__": "__main__"}; exec(compile(s2, "gu71b_patched", "exec"), g2)
sv, t, e, dup, cidx = g2["sv"], g2["t"], g2["e"], g2["dup"], g2["cidx"]; rng = np.random.default_rng(20261230); row = dict(model="n43 breast 10-gene Cox formula", item="formula", file="GSE17705", n=len(t), pos=int(e.sum()), all=cidx(sv, t, e))
for tag, m in (("dup", dup), ("new", ~dup)):
    ix = np.where(m)[0]; v = [cidx(sv[j], t[j], e[j]) for j in (rng.choice(ix, len(ix)) for _ in range(2000))]; row.update({"n_" + tag: len(ix), "pos_" + tag: int(e[m].sum()), tag: cidx(sv[m], t[m], e[m]), "lo_" + tag: round(float(np.percentile(v, 2.5)), 3), "hi_" + tag: round(float(np.percentile(v, 97.5)), 3)})
T = pd.concat([T, pd.DataFrame([row])], ignore_index=True); T.to_csv(P + "/results/figdata/f5e_b8_boot.tsv", sep="\t", index=False); pd.set_option("display.width", 250); print(T.drop(columns=["file", "missing"]).to_string(index=False))
# membership of the three ulcerative colitis series
con = sqlite3.connect(P + "/tool/geotwin.sqlite"); rows = con.execute("select sg.gse, sg.gsm, fp.h from sg join fp on fp.gsm = sg.gsm where sg.gse in ('GSE87466','GSE87473','GSE92415')").fetchall(); M = pd.DataFrame(rows, columns=["gse", "gsm", "h"])
lab = {}
for l in open(P + "/data/hdr_full.jsonl"):
    h = json.loads(l)
    if h["gse"] in ("GSE87466", "GSE87473", "GSE92415"):
        acc = [v for k, v in h["sam"] if k == "geo_accession"][0]
        for k, v in h["sam"]:
            if k.startswith("characteristics") or k == "source_name_ch1":
                for gsm, x in zip(acc, v):
                    if re.search(r"normal|control|healthy", x, re.I): lab[gsm] = "control"
                    elif re.search(r"ulcerative|\bUC\b|colitis", x, re.I): lab.setdefault(gsm, "UC")
M["label"] = M.gsm.map(lab); M.to_csv(P + "/results/figdata/f5f_uc.tsv", sep="\t", index=False); print(M.groupby(["gse", "label"], dropna=False).size()); print("unique arrays", M.h.nunique(), "rows", len(M)); print("GF03_DONE")
