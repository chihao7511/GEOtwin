# Fig. 3: declarations do not prevent co-use, and correlation-based detection misses duplicates in submitter-processed matrices
import sys; sys.path.insert(0, "/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220/scripts")
from gtfig import *
import json, re
cv = Canvas(207, "Fig3"); fig = cv.fig
def swatches(x, y, items):
    for c_, t_ in items:
        fig.patches.append(Rectangle((x / W, 1 - (y + 0.2) / cv.H), 1.8 / W, 1.8 / cv.H, fc=c_, lw=0, transform=fig.transFigure)); cv.text(x + 2.6, y, t_, fontsize=SM); x += 5.5 + len(t_) * 0.98
# ---------- a: declaration per series pair (unit histogram by year of the later series)
A = pd.read_csv(R + "b4c_pairs_annot.tsv", sep="\t"); Dd = pd.read_csv(R + "b4_declared.tsv", sep="\t")[["g1", "g2", "gse_mention", "gsm_relation", "same_pmid", "declared"]].rename(columns={"same_pmid": "sp"}); A = A.merge(Dd, on=["g1", "g2"], how="left")
A["cat"] = np.where(A.gsm_relation, 4, np.where(A.gse_mention, 3, np.where(A.sp, 2, np.where(A.ov >= .5, 1, 0)))); A["yl"] = np.maximum(A.y1, A.y2).clip(2004, 2026)
Bd = pd.read_csv(R + "b10_declared.tsv", sep="\t"); Bd["cat"] = np.where(Bd.gsm_relation, 4, np.where(Bd.gse_mention, 3, np.where(Bd.same_pmid, 2, np.where(Bd.ov >= .5, 1, 0))))
CA = ["#D9D9D9", "#8C8C8C", "#B2DF8A", "#33A02C", "#00441B"]; bw_ = 8; ys = list(range(2004, 2027)); nrow = int(np.ceil(A.groupby("yl").size().max() / bw_)); img = np.full((nrow, len(ys) * (bw_ + 1) + 4 + bw_), -1.0)
def fill(img, x0, cats):
    cats = np.sort(np.asarray(cats))[::-1]
    for k, c_ in enumerate(cats): img[k // bw_, x0 + k % bw_] = c_
for j, y in enumerate(ys): fill(img, j * (bw_ + 1), A[A.yl == y].cat.values)
xo = len(ys) * (bw_ + 1) + 4; fill(img, xo, Bd.cat.values)
cv.tag(2, 6, "a", "Declaration in GEO, per twin series pair")
ax = cv.ax(12, 11, 80, 80 * nrow / img.shape[1]); ax.imshow(np.ma.masked_less(img, 0), origin="lower", aspect="auto", cmap=ListedColormap(CA), vmin=0, vmax=4, interpolation="nearest"); clean(ax); ax.set_xticks([(y - 2004) * (bw_ + 1) + bw_ / 2 - 0.5 for y in (2005, 2010, 2015, 2020, 2025)] + [xo + bw_ / 2 - 0.5]); ax.set_xticklabels(["2005", "2010", "2015", "2020", "2025", "Other\narrays"], linespacing=1.0)
ax.set_yticks([-0.5, 200 / bw_ - 0.5, 400 / bw_ - 0.5]); ax.set_yticklabels(["0", "200", "400"]); ax.set_ylabel("Series pairs"); ax.set_xlabel("Submission year of the later series", x=0.45)
ax.text(0.01, 0.97, "Affymetrix: %d of %s declared (%.1f%%)\nOther arrays: %d of %d (%.1f%%)" % (A.declared.sum(), format(len(A), ","), 100 * A.declared.mean(), Bd.declared.sum(), len(Bd), 100 * Bd.declared.mean()), transform=ax.transAxes, va="top", fontsize=SM, linespacing=1.15)
ya = 11 + 80 * nrow / img.shape[1]; swatches(8, ya + 11.5, ((CA[4], "sample-level relation"), (CA[3], "series named in the record"), (CA[2], "shared publication"))); swatches(8, ya + 14.5, ((CA[1], "undeclared, overlap ≥50%"), (CA[0], "undeclared, overlap <50%")))
print("a pairs", len(A), "declared", int(A.declared.sum()), "cat", A.cat.value_counts().sort_index().to_dict(), "| other", len(Bd), int(Bd.declared.sum()), Bd.cat.value_counts().sort_index().to_dict(), "declared!=cat>=2:", int(((A.cat >= 2) != A.declared).sum()), int(((Bd.cat >= 2) != Bd.declared).sum()), "rows", nrow)
# ---------- b: co-use with and without declaration
C2 = pd.read_csv(R + "c2_pairs.tsv", sep="\t"); C2 = C2[C2.den >= 5].copy(); C2["rate"] = C2.num / C2.den; cv.tag(97, 6, "b", "Co-use by declaration")
ax = cv.ax(107, 15, 31, 23); grid = np.linspace(0, 1, 200); rng = np.random.default_rng(5)
for i, (d_, c_) in enumerate(((True, C["decl"]), (False, C["undecl"]))):
    v = C2[C2.declared == d_]; halfviolin(ax, v.rate.values, i + 0.06, c_, grid, side=1, width=0.36, bw=0.05); box(ax, v.rate.values, i, width=0.08); ax.scatter(i - 0.08 - rng.uniform(0, 0.3, len(v)), v.rate, s=1.2, c=c_, linewidths=0, alpha=0.6, rasterized=True)
    ax.text(i, 1.05, "%.1f%%\n%s/%s" % (100 * v.num.sum() / v.den.sum(), format(int(v.num.sum()), ","), format(int(v.den.sum()), ",")), ha="center", va="bottom", fontsize=SM, linespacing=1.1); print("b", d_, len(v), int(v.num.sum()), int(v.den.sum()), "%.4f" % (v.num.sum() / v.den.sum()))
ax.set_xticks([0, 1]); ax.set_xticklabels(["Declared\n(%d pairs)" % (C2.declared).sum(), "Not declared\n(%d pairs)" % (~C2.declared).sum()], linespacing=1.05); ax.set_xlim(-0.5, 1.5); ax.set_ylim(-0.02, 1.03); ax.set_yticks([0, .5, 1]); ax.set_yticklabels(["0", "50", "100"]); ax.set_ylabel("Papers also using the twin (%)")
# ---------- c: mentions of duplication in affected papers
EP = {}
for l in open(D + "epmc_geo_all.jsonl"):
    x = json.loads(l)
    if x.get("pmid"): EP[str(x["pmid"])] = int(x.get("pubYear") or 0)
FT = {}
for l in open(D + "c1_abstracts.jsonl"): x = json.loads(l); FT[str(x["pmid"])] = x.get("infull")
Pp = pd.read_csv(R + "b4c_papers.tsv", sep="\t", dtype={"pmid": str}); af = Pp[Pp.N].copy(); Hh = json.load(open(D + "c3_hits.json")); dw = set(map(str, Hh["dupwords"])); dg = set(map(str, Hh["doppelgangR"])); af["year"] = af.pmid.map(lambda p: EP.get(p, 0)); af = af.sort_values(["year", "pmid"]).reset_index(drop=True)
af["k"] = [3 if p in dg else (2 if p in dw else (1 if FT.get(p) == "Y" else 0)) for p in af.pmid]; nc_ = 80; nr_ = int(np.ceil(len(af) / nc_)); g = np.full(nr_ * nc_, -1.0); g[: len(af)] = af.k.values; g = g.reshape(nr_, nc_)
cv.tag(143, 6, "c", "Mentions of duplication"); ax = cv.ax(145, 11, 30, 30 * nr_ / nc_); ax.imshow(np.ma.masked_less(g, 0), aspect="auto", cmap=ListedColormap(["#FFFFFF", "#D4D4D4", C["dup"], "#000000"]), vmin=0, vmax=3, interpolation="nearest"); [s.set_visible(True) for s in ax.spines.values()]; [s.set_linewidth(0.3) for s in ax.spines.values()]; ax.set_xticks([]); ax.set_yticks([])
yc = 11 + 30 * nr_ / nc_; ax.set_xlabel("%s affected papers by year" % format(len(af), ","), labelpad=2); swatches(144, yc + 5.2, ((C["dup"], "duplicate-sample phrase, %d" % af.pmid.isin(dw).sum()),)); swatches(144, yc + 8.2, (("#000000", "doppelgangR, %d" % (af.k == 3).sum()),))
print("c", af.k.value_counts().sort_index().to_dict(), "dw in affected", int(af.pmid.isin(dw).sum()), "full text", sum(FT.get(p) == "Y" for p in af.pmid), "grid", nr_, nc_)
# ---------- d-f composite: 59 pairs with duplicates, 58 without
Z = pd.read_csv(R + "u4b_h2h.tsv", sep="\t"); B6 = pd.read_csv(R + "b6_h2h.tsv", sep="\t"); Bb = B6[B6.part == "B"][["g1", "g2", "t95_tp", "t95_fp", "t90_tp", "t90_fp"]]; Z = Z.merge(Bb, on=["g1", "g2"], how="left"); Z["key"] = Z.g1 + "|" + Z.g2
TW = pd.read_csv(FD + "f3_twincor.tsv", sep="\t"); OT = pd.read_csv(FD + "f3_othercor.tsv", sep="\t"); OH = pd.read_csv(FD + "f3_otherhist.tsv", sep="\t")
for d_ in (TW, OT, OH): d_["key"] = d_.g1 + "|" + d_.g2
tw = TW[TW.set == "sub"]; med = tw.groupby("key").r.median(); pos = Z[Z.cls == "pos"].copy(); pos["med"] = pos.key.map(med); pos = pos.sort_values("med", ascending=False); ot = OT[OT.set == "sub"].set_index("key"); neg = Z[Z.cls == "neg"].copy(); neg["mx"] = neg.key.map(ot.mx); neg = neg.sort_values("mx", ascending=False)
print("d pos", len(pos), "neg", len(neg), "twins", len(tw), "check twins", int(pos.twins.sum()), "median of medians %.3f" % pos.med.median(), "share r>=.99 %.3f" % (tw.r >= .99).mean(), "pairs med>=.99", int((pos.med >= .99).sum()))
edges = np.r_[-1, np.arange(0.5, 1.0001, 0.02)]; nb = len(edges) - 1; cw = 1.196; xp = 35; wp = cw * len(pos); xn = xp + wp + 2; wn = cw * len(neg); y0 = 51
def hist_twin(keys):
    M = np.full((nb, len(keys)), np.nan)
    for j, k in enumerate(keys):
        v = tw[tw.key == k].r.values
        if len(v): M[:, j] = np.histogram(np.minimum(v, 0.99999), edges)[0] / len(v)
    return M
def hist_other(keys):
    M = np.full((nb, len(keys)), np.nan); oh = OH[OH.set == "sub"]
    for j, k in enumerate(keys):
        v = oh[oh.key == k].sort_values("bin").n.values
        if len(v): c_ = np.r_[v[0], v[1:].reshape(-1, 2).sum(1)]; M[:, j] = c_ / c_.sum()
    return M
cv.tag(2, y0, "d", "Correlation between arrays of two series, submitter-processed matrices")
ab = cv.ax(xp, y0 + 4.5, wp, 5); ab.bar(np.arange(len(pos)), pos.twins, width=0.8, color="#4D4D4D", lw=0); ab.set_yscale("log"); ab.set_xlim(-0.5, len(pos) - 0.5); ab.set_xticks([]); ab.set_yticks([10, 100]); ab.set_yticklabels(["10", "100"]); ab.minorticks_off(); ab.set_ylabel("Duplicate\narrays", rotation=0, ha="right", va="center", labelpad=3, linespacing=1.0)
cv.text(xp, y0 + 2.6 + 0.2, "", fontsize=SM); cv.text(xp + wp / 2, y0 + 3.6, "%d series pairs sharing arrays" % len(pos), fontsize=SM, ha="center"); cv.text(xn + wn / 2, y0 + 3.6, "%d series pairs sharing none" % len(neg), fontsize=SM, ha="center")
yb1 = y0 + 11; hb = 1.0 * nb; nrmT = Normalize(0, 1); nrmO = LogNorm(1e-5, 1)
def hax(x, y, w, M, cmap, norm, lab):
    a_ = cv.ax(x, y, w, hb); Mm = M.copy(); Mm[Mm <= 0] = np.nan; im = a_.imshow(Mm, origin="lower", aspect="auto", cmap=bad(cmap, "#FFFFFF"), norm=norm, interpolation="nearest"); [s.set_visible(True) for s in a_.spines.values()]; [s.set_linewidth(0.3) for s in a_.spines.values()]; a_.set_xticks([]); a_.axhline(0.5, color="black", lw=0.3)
    a_.set_yticks([0, 13, nb - 0.5] if lab else []); a_.set_yticklabels(["<0.5", "0.75", "1"] if lab else [])
    if lab: a_.set_ylabel(lab, rotation=0, ha="right", va="center", labelpad=3, linespacing=1.05)
    return im
imT = hax(xp, yb1, wp, hist_twin(list(pos.key)), SEQ_O, nrmT, "Duplicate\narray pairs,\ncorrelation"); yb2 = yb1 + hb + 1.5
imO = hax(xp, yb2, wp, hist_other(list(pos.key)), SEQ_K, nrmO, "Unrelated\narray pairs,\ncorrelation"); hax(xn, yb2, wn, hist_other(list(neg.key)), SEQ_K, nrmO, None)
cv.cbar(imT, xn + 2, yb1 + 5, 22, "Share of duplicate pairs (%)", [0, .5, 1], ticklabels=["0", "50", "100"]); cv.cbar(imO, xn + 2, yb1 + 16, 22, "Share of unrelated pairs", [1e-5, 1e-3, 1e-1], ticklabels=["10$^{-5}$", "10$^{-3}$", "10$^{-1}$"])
ap = cv.ax(xn + 40, yb1 + 1.5, 28, 19); mid = np.r_[0.48, (edges[1:-1] + edges[2:]) / 2]; hT = np.histogram(np.minimum(tw.r.values, 0.99999), edges)[0]; oh = OH[(OH.set == "sub") & OH.key.isin(set(pos.key))].groupby("bin").n.sum().sort_index().values; hO = np.r_[oh[0], oh[1:].reshape(-1, 2).sum(1)]
ap.step(mid, hO / hO.sum(), where="mid", color="#4D4D4D", lw=0.8); ap.step(mid, hT / hT.sum(), where="mid", color=C["dup"], lw=0.8); ap.set_yscale("log"); ap.set_ylim(1e-6, 2); ap.set_yticks([1e-6, 1e-3, 1]); ap.set_xlim(0.46, 1.01); ap.set_xticks([0.48, 0.75, 1]); ap.set_xticklabels(["<0.5", "0.75", "1"]); ap.minorticks_off(); ap.set_xlabel("Correlation"); ap.set_ylabel("Share of array pairs")
ap.text(0.42, 0.25, "duplicates", color=C["dup"], transform=ap.transAxes, va="top", fontsize=SM); ap.text(0.42, 0.13, "unrelated", color="#4D4D4D", transform=ap.transAxes, va="top", fontsize=SM); print("d pooled: duplicates", int(hT.sum()), "unrelated", int(hO.sum()), "unrelated >=0.98 %.2e" % (hO[-1] / hO.sum()), "duplicates >=0.98 %.3f" % (hT[-1] / hT.sum()))
# e: recall, f: false positives
ME = [("doppelgangR default", "dg"), ("doppelgangR 0.95", "t95"), ("doppelgangR 0.90", "t90"), ("Correlation ≥ 0.99", "c99"), ("Correlation ≥ 0.95", "c95")]; ye = yb2 + hb + 6; rh = 2.2
Rc = np.array([pos[m + "_tp"].values / pos.twins.values for _, m in ME]); allz = pd.concat([pos, neg])
cv.tag(2, ye, "e", "Recall per series pair"); ax = cv.ax(xp, ye + 4, wp, rh * len(ME)); imR = ax.imshow(Rc, aspect="auto", cmap=SEQ_B, vmin=0, vmax=1, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(len(ME))); ax.set_yticklabels(["%s · %.1f%%" % (n_, 100 * pos[m + "_tp"].sum() / pos.twins.sum()) for n_, m in ME])
for i in range(1, len(ME)): ax.axhline(i - 0.5, color="white", lw=0.4)
cv.cbar(imR, xn + 2, ye + 6.5, 22, "Recall (%)", [0, .5, 1], ticklabels=["0", "50", "100"])
yf = ye + 4 + rh * len(ME) + 5; cv.tag(2, yf, "f", "False-positive calls per series pair"); nrmF = LogNorm(1, 1e5)
for x_, w_, d_, lab in ((xp, wp, pos, True), (xn, wn, neg, False)):
    Fp = np.array([d_[m + "_fp"].values.astype(float) for _, m in ME]); Fp[Fp <= 0] = np.nan; ax = cv.ax(x_, yf + 4, w_, rh * len(ME)); imF = ax.imshow(Fp, aspect="auto", cmap=bad(SEQ_P, "#F3F3F3"), norm=nrmF, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(len(ME)) if lab else [])
    if lab: ax.set_yticklabels(["%s · %s" % (n_, format(int(allz[m + "_fp"].sum()), ",")) for n_, m in ME])
    for i in range(1, len(ME)): ax.axhline(i - 0.5, color="white", lw=0.4)
cv.cbar(imF, xn + 36, ye + 6.5, 22, "False-positive array pairs", [1, 100, 1e4], ticklabels=["1", "100", "10,000"])
for n_, m in ME: tp = pos[m + "_tp"].sum(); fp = allz[m + "_fp"].sum(); print("e/f", n_, "recall %.4f" % (tp / pos.twins.sum()), "FP", int(fp), "precision %.4f" % (tp / (tp + fp)), "pairs with any FP: pos %d neg %d" % ((pos[m + "_fp"] > 0).sum(), (neg[m + "_fp"] > 0).sum()))
# ---------- g: before and after uniform reprocessing (12 pairs)
yg = yf + 4 + rh * len(ME) + 5; cv.tag(2, yg, "g", "Duplicate-array correlation before and after uniform reprocessing"); A6 = B6[B6.part == "A"].copy(); A6["key"] = A6.g1 + "|" + A6.g2; s_ = TW[TW.set == "b6_sub"]; u_ = TW[TW.set == "b6_uni"]; o6 = OT[OT.set.isin(["b6_sub", "b6_uni"])].set_index(["set", "key"])
keys = list(s_.groupby("key").r.median().sort_values(ascending=False).index); ax = cv.ax(14, yg + 5, 96, 27); grid = np.linspace(0, 1, 400); rng = np.random.default_rng(7)
for i, k in enumerate(keys):
    a_ = s_[s_.key == k].r.values; b_ = u_[u_.key == k].r.values; halfviolin(ax, a_, i - 0.04, C["asis"], np.linspace(max(0, a_.min() - 0.05), min(1, a_.max() + 0.05), 200), side=-1, width=0.4, bw=0.03); ax.scatter(i - 0.06 - rng.uniform(0, 0.3, len(a_)), a_, s=1.3, c=C["asis"], linewidths=0, alpha=0.8, zorder=3); ax.scatter(i + 0.08 + rng.uniform(0, 0.3, len(b_)), b_, s=1.3, c=C["dd"], linewidths=0, alpha=0.8, zorder=3)
    for st, c_, x0, x1 in (("b6_sub", C["asis"], i - 0.42, i - 0.02), ("b6_uni", C["dd"], i + 0.02, i + 0.42)):
        if (st, k) in o6.index: ax.plot([x0, x1], [o6.loc[(st, k), "mx"]] * 2, color=c_, lw=0.8, solid_capstyle="butt", zorder=4)
ax.axhline(0.99, color="black", lw=0.3, ls=(0, (3, 2))); ax.set_xlim(-0.6, len(keys) - 0.4); ax.set_ylim(-0.03, 1.03); ax.set_xticks(range(len(keys))); ax.set_xticklabels([k.replace("GSE", "").replace("|", "\n") for k in keys], linespacing=1.0); ax.set_ylabel("Correlation"); ax.set_xlabel("Series pair (GSE accession numbers)")
swatches(14, yg + 43.5, ((C["asis"], "submitter-processed"), (C["dd"], "reprocessed from CEL files"))); cv.text(72, yg + 43.5, "—", fontsize=SM, color=C["asis"], fontweight="bold"); cv.text(74.6, yg + 43.5, "—", fontsize=SM, color=C["dd"], fontweight="bold"); cv.text(78, yg + 43.5, "highest correlation between unrelated arrays", fontsize=SM)
print("g pairs", len(keys), "twins sub", len(s_), "uni", len(u_), "uni min r %.5f" % u_.r.min(), "sub median %.3f" % s_.r.median(), "max unrelated sub %.4f uni %.4f" % (o6.loc["b6_sub"].mx.max(), o6.loc["b6_uni"].mx.max()))
# recall before and after, by method
A6 = A6.set_index("key").loc[keys]; Zk = Z.set_index("key").loc[keys]; tb = np.array([Zk.dg_tp / Zk.twins, A6.dg_tp / A6.twins, Zk.c99_tp / Zk.twins, A6.c99_tp / A6.twins, np.log10(1 + Zk.c95_fp.values) / 5, np.log10(1 + A6.c95_fp.values) / 5])
ax = cv.ax(151, yg + 5, 26, 13.2); ax.imshow(tb[:4], aspect="auto", cmap=SEQ_B, vmin=0, vmax=1, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(4)); ax.set_yticklabels(["doppelgangR, before · %.0f%%" % (100 * Zk.dg_tp.sum() / Zk.twins.sum()), "after · %.0f%%" % (100 * A6.dg_tp.sum() / A6.twins.sum()), "Correlation ≥ 0.99, before · %.0f%%" % (100 * Zk.c99_tp.sum() / Zk.twins.sum()), "after · %.0f%%" % (100 * A6.c99_tp.sum() / A6.twins.sum())])
for i in range(1, 4): ax.axhline(i - 0.5, color="white", lw=0.4 if i != 2 else 1.2)
ax.set_xlabel("Recall, same 12 pairs", labelpad=2); print("g recall dg before %.3f after %.3f | c99 before %.3f after %.3f | c99 FP after %d, dg FP after %d" % (Zk.dg_tp.sum() / Zk.twins.sum(), A6.dg_tp.sum() / A6.twins.sum(), Zk.c99_tp.sum() / Zk.twins.sum(), A6.c99_tp.sum() / A6.twins.sum(), A6.c99_fp.sum(), A6.dg_fp.sum()))
cv.save(final="final" in sys.argv)
