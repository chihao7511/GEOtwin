#!/usr/bin/env python
"""gu71 B8: recompute printed models on duplicated vs new samples of their validation series (report only)."""
import sys, json, gzip, re, numpy as np, pandas as pd
P = sys.argv[1]; fp = dict(l.rstrip("\n").split("\t")[:2] for l in open(f"{P}/data/fp_map.tsv")); MI = pd.read_csv(f"{P}/data/mat_index.tsv", sep="\t"); ALIAS = {"FAM46C": "TENT5C"}
H = {}
for l in open(f"{P}/data/hdr_full.jsonl"): h = json.loads(l); H[h["file"]] = h
def rd(f):
    p = [x.strip() for x in open(f"{P}/data/mat/{f}.probe")]; g = [x.strip() for x in open(f"{P}/data/mat/{f}.gsm")]; return pd.DataFrame(np.fromfile(f"{P}/data/mat/{f}.bin", "<f4").reshape(len(g), len(p)).T, index=p, columns=g)
def ann(gpl):
    m = {}; t = False
    for l in gzip.open(f"{P}/data/gpl/{gpl}.annot.gz", "rt", errors="replace"):
        if l.startswith("!platform_table_begin"): t = True; continue
        if not t or l.startswith("ID\t") or l.startswith("!"): continue
        q = l.split("\t")
        if len(q) > 2 and q[2]:
            for s in q[2].split("///"): m.setdefault(s, []).append(q[0])
    return m
def gsms(series): return {g for f in MI.file[MI.gse == series] for g in open(f"{P}/data/mat/{f}.gsm").read().split()}
def lab(f, pat_case, pat_ctrl):
    h = H[f]; acc = [v for k, v in h["sam"] if k == "geo_accession"][0]; y = {}
    for k, v in h["sam"]:
        if k.startswith("characteristics") or k == "source_name_ch1":
            for g, x in zip(acc, v):
                if re.search(pat_case, x, re.I): y[g] = 1
                elif re.search(pat_ctrl, x, re.I): y[g] = 0
    return y
def auc(s, y):
    s = np.asarray(s, float); y = np.asarray(y); r = pd.Series(s).rank().values; n1 = y.sum(); n0 = len(y) - n1; return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / n1 / n0) if n1 >= 5 and n0 >= 5 else np.nan
def cidx(s, t, e):
    s, t, e = map(np.asarray, (s, t, e)); num = den = 0.0
    for i in np.where(e == 1)[0]:
        m = t > t[i]; den += m.sum(); num += (s[i] > s[m]).sum() + .5 * (s[i] == s[m]).sum()
    return num / den if den else np.nan
SV = pd.read_csv(f"{P}/data/surv.tsv", sep="\t"); SV = SV[SV.time > 0]
def score(X, A, w):
    z = []; miss = []
    for g, c in w.items():
        pr = [p for p in A.get(ALIAS.get(g, g), []) if p in X.index]
        if not pr: miss.append(g); continue
        v = X.loc[pr].mean(0); z.append(c * (v - v.mean()) / v.std())
    return sum(z), miss
def run(tag, f, gpl, train, w, kind, labels=None, end="OS", orient=None):
    X = rd(f); X = X.loc[:, [g for g in X.columns if g in fp]]; A = ann(gpl); th = {fp[g] for s in train for g in gsms(s) if g in fp} - {None}; tg = {g for s in train for g in gsms(s)}
    dup = np.array([(fp[g] in th) or (g in tg) for g in X.columns]); out = []
    for name, ww in w:
        if orient is not None:
            Xo = rd(orient[0]); so, _ = score(Xo, A, ww); yo = lab(orient[0], *orient[1:]); k = [g for g in Xo.columns if g in yo]; sg = 1 if auc(so[k], [yo[g] for g in k]) >= .5 else -1; ww = {g: sg * c for g, c in ww.items()}
        s, miss = score(X, A, ww)
        if isinstance(s, int): out.append(dict(model=tag, item=name, file=f, missing=",".join(miss))); continue
        if kind == "dx":
            y = labels; k = np.array([g in y for g in X.columns]); yy = np.array([y.get(g, 0) for g in X.columns]); f2 = lambda m: (auc(s[m & k], yy[m & k]), int((m & k).sum()), int(yy[m & k].sum()))
        else:
            d = SV[(SV.gse == f.split("-")[0]) & (SV.end == end)].drop_duplicates("gsm").set_index("gsm"); k = np.array([g in d.index for g in X.columns]); t = np.array([d.time.get(g, np.nan) for g in X.columns]); e = np.array([d.event.get(g, 0) for g in X.columns]); f2 = lambda m: (cidx(s[m & k].values, t[m & k], e[m & k]), int((m & k).sum()), int(e[m & k].sum()))
        a, b, c = f2(np.ones(len(dup), bool)), f2(dup), f2(~dup); out.append(dict(model=tag, item=name, file=f, n=a[1], pos=a[2], all=round(a[0], 3), n_dup=b[1], pos_dup=b[2], dup=round(b[0], 3) if b[0] == b[0] else None, n_new=c[1], pos_new=c[2], new=round(c[0], 3) if c[0] == c[0] else None, missing=",".join(miss)))
    return out
O = []
# n=26 AML six-gene formula (trained on GSE37642 GPL96 arm)
w26 = {"ARTN": -0.257, "IL5RA": -0.4, "LTK": -0.239, "SERPINI2": 0.534, "SLC9A3R2": -0.53, "TPPP3": -0.189}
O += run("n26 AML 6-gene Cox formula", "GSE12417-GPL96", "GPL96", ["GSE37642"], [("formula", w26)], "os"); O += run("n26 AML 6-gene Cox formula", "GSE12417-GPL570", "GPL570", ["GSE37642"], [("formula", w26)], "os")
# n=58 AML FHL1 (trained on GSE12417, validated in GSE37642)
O += run("n58 AML FHL1", "GSE37642-GPL96", "GPL96", ["GSE12417"], [("FHL1", {"FHL1": 1})], "os"); O += run("n58 AML FHL1", "GSE37642-GPL570", "GPL570", ["GSE12417"], [("FHL1", {"FHL1": 1})], "os")
# n=18 periodontitis (discovery GSE10334 -> validation GSE16134)
yp = lab("GSE16134", "Diseased", "Healthy"); O += run("n18 periodontitis", "GSE16134", "GPL570", ["GSE10334"], [(g, {g: 1}) for g in ("CXCR4", "LY96", "C3")] + [("3-gene sum", {"CXCR4": 1, "LY96": 1, "C3": 1})], "dx", yp)
# n=46 periodontitis reverse (discovery GSE16134 -> validation GSE10334)
O += run("n46 periodontitis", "GSE10334", "GPL570", ["GSE16134"], [(g, {g: 1}) for g in ("CFI", "DDIT4L", "FAM46C")], "dx", lab("GSE10334", "Diseased", "Healthy"))
# n=21 paediatric sepsis (discovery GSE13904 -> validation GSE26440), direction taken from the discovery series
O += run("n21 sepsis", "GSE26440", "GPL570", ["GSE13904"], [(g, {g: 1}) for g in ("HCK", "NOG", "RNF125")], "dx", lab("GSE26440", "septic shock", "normal control"), orient=("GSE13904", r"^(Sepsis|Septic Shock)_", "^Control_"))
# UC models validated in GSE92415 (trained on series containing GSE87466 / GSE87473)
yu = lab("GSE92415", "Ulcerative", "Healthy"); O += run("n36 UC 4-gene logistic", "GSE92415", "GPL13158", ["GSE87466", "GSE75214"], [("formula", {"CTSK": 1.9999, "PDE4B": 0.5528, "PFKFB3": 0.8362, "NAAA": -4.0099})], "dx", yu)
O += run("n29 UC hub genes", "GSE92415", "GPL13158", ["GSE87473"], [(g, {g: c}) for g, c in (("HIF1A", 1), ("S100A8", 1), ("CYBB", 1), ("GLS", -1))], "dx", yu)
O += run("n50 UC (validation GSE87466)", "GSE87466", "GPL13158", ["GSE75214", "GSE87473", "GSE92415"], [(g, {g: c}) for g, c in (("ANXA5", 1), ("NR1H4", -1))], "dx", lab("GSE87466", "Ulcerative", "Normal"))
T = pd.DataFrame(O); T.to_csv(f"{P}/results/b8_recompute.tsv", sep="\t", index=False); pd.set_option("display.width", 250); print(T.to_string(index=False)); print("B8_DONE")
