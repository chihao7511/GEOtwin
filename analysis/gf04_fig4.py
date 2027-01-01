# Fig. 4: random labels under three ways of using a twin pair (external validation, pooled cohort, parallel cohorts)
import sys; sys.path.insert(0, "/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220/scripts")
from gtfig import *
cv = Canvas(219, "Fig4"); fig = cv.fig
BINS = [0, .2, .4, .6, .8, 1.0001]; BL = ["<20", "20–40", "40–60", "60–80", "≥80"]
# ---------- a: one directed pair, replicate 1
va = pd.read_csv(FD + "f4a_val.tsv", sep="\t"); tr = pd.read_csv(FD + "f4a_train.tsv", sep="\t")
cv.tag(2, 6, "a", "One directed pair under the two evaluations")
hs = sorted(set(va.h[va.dup])); pos = {h: i for i, h in enumerate(hs)}
tr["x"] = [pos.get(h, np.nan) for h in tr.h]; va["x"] = [pos.get(h, np.nan) for h in va.h]
tr.loc[tr.x.isna(), "x"] = len(hs) + np.arange(tr.x.isna().sum()); va.loc[va.x.isna(), "x"] = len(hs) + np.arange(va.x.isna().sum())
ax = cv.ax(9, 11, 52, 25); col = lambda d, y: {(1, 1): "#B2182B", (1, 0): "#F4A582", (0, 1): "#4D4D4D", (0, 0): "#C8C8C8"}[(int(d), int(y))]
for df, y0, isd in ((tr, 1.0, tr.inval), (va, 0.0, va.dup)):
    ax.add_collection(LineCollection([[(x, y0), (x, y0 + 0.28)] for x in df.x], colors=[col(d, y) for d, y in zip(isd, df.y)], linewidths=0.42))
ax.add_collection(LineCollection([[(pos[h], 0.3), (pos[h], 0.98)] for h in hs], colors=C["dup"], linewidths=0.12, alpha=0.55))
ax.set_xlim(-3, max(tr.x.max(), va.x.max()) + 3); ax.set_ylim(-0.42, 1.72); frameless(ax); ax.set_xticks([]); ax.set_yticks([])
ax.text(0, 1.36, "GSE14333, training series, %d arrays" % len(tr), fontsize=SM, va="bottom"); ax.text(0, -0.08, "GSE17536, validation series, %d arrays" % len(va), fontsize=SM, va="top")
ax.text(len(hs) / 2, 0.64, "%d arrays present in both" % len(hs), fontsize=SM, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=0.6))
for k, (lab, c1, c0) in enumerate((("Copy", "#B2182B", "#F4A582"), ("Not shared", "#4D4D4D", "#C8C8C8"))):
    x0 = 196; yk = 0.66 - k * 0.34; ax.add_patch(Rectangle((x0, yk), 5, 0.2, fc=c1, lw=0)); ax.add_patch(Rectangle((x0 + 5, yk), 5, 0.2, fc=c0, lw=0)); ax.text(x0 + 13, yk + 0.1, lab, fontsize=SM, va="center")
for j, (sc, lab, c) in enumerate((("s_as", "As-is", C["asis"]), ("s_dd", "De-duplicated", C["dd"]))):
    a2 = cv.ax(71 + j * 25, 11, 18, 25); s = va[sc].values; y = va.y.values
    for g in (0, 1):
        m = y == g; a2.scatter(g + swarm_x(s[m], 0.36, 22), s[m], s=2.2, c=np.where(va.dup[m], C["dup"], "#4D4D4D"), linewidths=0, alpha=0.85)
        a2.plot([g - 0.4, g + 0.4], [np.median(s[m])] * 2, color="black", lw=0.8)
    r = pd.Series(s).rank().values; n1 = (y == 1).sum(); n0 = (y == 0).sum(); auc = (r[y == 1].sum() - n1 * (n1 + 1) / 2) / n1 / n0
    a2.set_xticks([0, 1]); a2.set_xticklabels(["0", "1"]); a2.set_xlim(-0.6, 1.6); a2.set_xlabel("Random label"); a2.set_ylabel("Linear predictor" if j == 0 else ""); a2.locator_params(axis="y", nbins=4)
    lo, hi = a2.get_ylim(); a2.set_ylim(lo, hi + 0.22 * (hi - lo)); a2.text(0.5, 0.97, "%s\nAUC %.2f" % (lab, auc), transform=a2.transAxes, ha="center", va="top", fontsize=SM, color=c, linespacing=1.05); print("a", lab, "AUC %.3f" % auc, "n", len(va), "dup", int(va.dup.sum()))
# ---------- b: pass rate by share of duplicated arrays
S = pd.read_csv(R + "u5a_bypair.tsv", sep="\t"); S["bin"] = np.digitize(S.frac, BINS) - 1
cv.tag(121, 6, "b", "Pass rate by share of duplicated arrays")
ax = cv.ax(131, 11, 46, 25); rng = np.random.default_rng(1)
for b in range(5):
    for k, (colm, c) in enumerate((("as", C["asis"]), ("dd", C["dd"]))):
        v = S.loc[S.bin == b, colm].values; x0 = b + (-0.2 if k == 0 else 0.2); ax.scatter(x0 + rng.uniform(-0.15, 0.15, len(v)), v + rng.uniform(-0.012, 0.012, len(v)), s=1.2, c=c, linewidths=0, alpha=0.55, zorder=2); box(ax, v, x0, 0.3, color="black", lw=0.5)
ax.axhline(0.05, color="black", lw=0.3, ls=(0, (3, 2))); ax.set_xticks(range(5)); ax.set_xticklabels(BL); ax.set_xlim(-0.55, 4.55); ax.set_ylim(-0.04, 1.06); ax.set_yticks([0, .25, .5, .75, 1]); ax.set_yticklabels(["0", "25", "50", "75", "100"])
ax.set_xlabel("Duplicated validation arrays (%)"); ax.set_ylabel("Replicates passing (%)"); print("b n per bin", S.groupby("bin").size().tolist(), "median as %.2f dd %.2f" % (S["as"].median(), S["dd"].median()))
ax.text(0.02, 1.0, "As-is", color=C["asis"], transform=ax.transAxes, fontsize=SM, va="bottom"); ax.text(0.17, 1.0, "De-duplicated", color=C["dd"], transform=ax.transAxes, fontsize=SM, va="bottom")
# ---------- c: AUC of every replicate
U = pd.read_csv(R + "u5a_null.tsv", sep="\t"); U = U[U.err.isna()]; S = S.sort_values("frac").reset_index(drop=True)
M = np.full((40, len(S)), np.nan)
for j, (t, v) in enumerate(zip(S.tr, S.va)):
    u = U[(U.tr == t) & (U.va == v)].sort_values("auc_as", ascending=False); M[:len(u), j] = u.auc_as.values; M[20:20 + len(u), j] = u.auc_dd.values
cv.tag(2, 49, "c", "Validation AUC in every replicate")
x0, w = 30, 147; ax = cv.ax(x0, 52.5, w, 1.6); ax.imshow(S.frac.values[None, :], aspect="auto", cmap=SEQ_K, vmin=0, vmax=1, interpolation="nearest", rasterized=True); frameless(ax); ax.set_xticks([]); ax.set_yticks([0]); ax.set_yticklabels(["Duplicated arrays"])
ax = cv.ax(x0, 54.8, w, 16); im = heat(ax, M, DIV, norm=TwoSlopeNorm(0.5, 0.2, 0.9)); ax.axhline(19.5, color="white", lw=1.0); ax.set_yticks([9.5, 29.5]); ax.set_yticklabels(["As-is, 20 replicates", "De-duplicated, 20 replicates"]); ax.set_xticks([])
ax.set_xlabel("%d directed series pairs, ordered by share of duplicated validation arrays" % len(S), labelpad=2)
cv.cbar(im, 147, 76.5, 27, "AUC", [0.2, 0.35, 0.5, 0.7, 0.9]); k = cv.ax(120, 76.5, 14, 1.3); k.imshow(np.linspace(0, 1, 50)[None, :], aspect="auto", cmap=SEQ_K, vmin=0, vmax=1); k.set_yticks([]); k.set_xticks([0, 49]); k.set_xticklabels(["0", "100%"]); k.tick_params(length=1.5, width=0.3, labelsize=SM, pad=1); [s.set_linewidth(0.3) for s in k.spines.values()]; k.spines["top"].set_visible(True); k.spines["right"].set_visible(True); k.set_xlabel("Duplicated arrays", fontsize=SM, labelpad=1)
print("c cells", int(np.isfinite(M).sum()), "pairs", len(S), "mean AUC as %.3f dd %.3f" % (np.nanmean(M[:20]), np.nanmean(M[20:])))
# ---------- d: model families
NS = pd.read_csv(R + "u5a_ns_bypair.tsv", sep="\t"); B = pd.read_csv(R + "b1a_bypair.tsv", sep="\t"); S0 = pd.read_csv(R + "u5a_bypair.tsv", sep="\t")
cv.tag(2, 89, "d", "Pass rate across model families")
def block(x, y, wd, rows, frac, labels, rh=2.3):
    ax = cv.ax(x, y, wd, 1.6); ax.imshow(frac[None, :], aspect="auto", cmap=SEQ_K, vmin=0, vmax=1, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks([])
    ax = cv.ax(x, y + 2.3, wd, rh * len(rows)); im = heat(ax, np.array(rows), SEQ_O, vmin=0, vmax=1); ax.set_xticks([]); ax.set_yticks(range(len(rows))); ax.set_yticklabels(labels)
    for i in range(2, len(rows), 2): ax.axhline(i - 0.5, color="white", lw=0.9)
    return ax, im
key = lambda d: d.tr + ">" + d.va
a_ = NS.merge(S0, on=["tr", "va"], suffixes=("_ns", "")).sort_values("frac"); rows = [a_["as"].values, a_["dd"].values, a_["as_ns"].values, a_["dd_ns"].values]
lab = ["LASSO after screening · as-is  %d%%" % round(100 * np.median(rows[0])), "de-duplicated  %d%%" % round(100 * np.median(rows[1])), "LASSO, no screening · as-is  %d%%" % round(100 * np.median(rows[2])), "de-duplicated  %d%%" % round(100 * np.median(rows[3]))]
ax, im = block(42, 93, 44, rows, a_.frac.values, lab); ax.set_xlabel("%d directed pairs" % len(a_), labelpad=2); print("d left", len(a_), [round(float(np.median(r)), 3) for r in rows])
b_ = B.pivot(index=["tr", "va"], columns="fam", values=["as", "dd"]); b_.columns = ["%s_%s" % c for c in b_.columns]; b_ = b_.reset_index().merge(S0, on=["tr", "va"]).sort_values("frac")
fam = [("as", "dd", "LASSO after screening"), ("as_R1", "dd_R1", "Ridge"), ("as_R2", "dd_R2", "Elastic net"), ("as_R3", "dd_R3", "Random forest"), ("as_R4", "dd_R4", "Signature score")]
rows = []; lab = []
for a, d, n in fam: rows += [b_[a].values, b_[d].values]; lab += ["%s · as-is  %d%%" % (n, round(100 * np.median(b_[a]))), "de-duplicated  %g%%" % round(100 * np.median(b_[d]), 1)]
ax, im = block(127, 93, 50, rows, b_.frac.values, lab); ax.set_xlabel("%d directed pairs, ordered by share of duplicated validation arrays" % len(b_), labelpad=2, x=0.2); print("d right", len(b_), [round(float(np.median(r)), 3) for r in rows])
cv.cbar(im, 42, 111, 27, "Replicates passing (%)", [0, .25, .5, .75, 1], ticklabels=["0", "25", "50", "75", "100"])
# ---------- e: null P values in one pooled pair
Pv = pd.read_csv(FD + "f4e_p.tsv", sep="\t"); b2 = pd.read_csv(R + "b2_bypair.tsv", sep="\t"); r = b2[(b2.g1 == "GSE28735") & (b2.g2 == "GSE62452")].iloc[0]
cv.tag(2, 128, "e", "Pooled cohort: null $\\mathit{P}$ values in one pair")
ax = cv.ax(11, 133, 36, 27); bins = np.linspace(0, 1, 41)
ax.hist(Pv.p_as, bins=bins, density=True, color=C["asis"], alpha=0.75, lw=0); ax.hist(Pv.p_dd, bins=bins, density=True, histtype="step", color=C["dd"], lw=0.9); ax.axhline(1, color="black", lw=0.3, ls=(0, (3, 2)))
ax.set_xlabel("$\\mathit{P}$ under random labels"); ax.set_ylabel("Density"); ax.set_xlim(0, 1); ax.set_xticks([0, .25, .5, .75, 1]); ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
ax.text(0.97, 0.97, "As-is: %.1f%% below 0.05, λ %.2f" % (100 * (Pv.p_as < .05).mean(), r.lam_as), transform=ax.transAxes, ha="right", va="top", fontsize=SM, color=C["asis"]); ax.text(0.97, 0.87, "De-duplicated: %.1f%%, λ %.2f" % (100 * (Pv.p_dd < .05).mean(), r.lam_dd), transform=ax.transAxes, ha="right", va="top", fontsize=SM, color=C["dd"])
ax.text(0.97, 0.75, "GSE28735 + GSE62452\n220 arrays, 130 unique", transform=ax.transAxes, ha="right", va="top", fontsize=SM, linespacing=1.1); print("e n P", len(Pv), "lam", r.lam_as, r.lam_dd)
# ---------- f: pooled cohort, per series pair
b2 = b2.sort_values("ratio").reset_index(drop=True); b2["lam_exp"] = (3 * b2.ratio - 2) / b2.ratio
cv.tag(53, 128, "f", "Pooled cohort, per series pair")
x0, w, rh = 92, 85, 2.6; y = 133
def strip(y, vals, cmap, vmin, vmax, labels, norm=None):
    ax = cv.ax(x0, y, w, rh * len(vals)); im = heat(ax, np.array(vals), cmap, vmin=vmin, vmax=vmax, norm=norm); ax.set_xticks([]); ax.set_yticks(range(len(vals))); ax.set_yticklabels(labels); return ax, im
ax, i0 = strip(y, [b2.ratio.values], SEQ_K, 1, 2, ["Pooled / unique arrays"]); y += rh + 0.8
ax, i1 = strip(y, [b2.p05_as.values, b2.p05_dd.values], SEQ_O, 0, 0.2, ["False-positive rate · as-is", "de-duplicated"]); y += 2 * rh + 0.8
ax, i2 = strip(y, [b2.lam_as.values, b2.lam_dd.values, b2.lam_exp.values], SEQ_P, 0.8, 2.4, ["Inflation λ · as-is", "de-duplicated", "expected from duplication"]); y += 3 * rh + 0.8
ax, i3 = strip(y, [b2.anybh_as.values, b2.anybh_dd.values], SEQ_G, 0, 1, ["Any FDR discovery · as-is", "de-duplicated"]); y += 2 * rh
ax.set_xlabel("%d series pairs, ordered by pooled / unique arrays" % len(b2), labelpad=2)
yb = y + 6.5; cv.cbar(i0, 57, yb, 17, "Pooled / unique", [1, 1.5, 2]); cv.cbar(i1, 84, yb, 22, "False positives (%)", [0, .05, .1, .15, .2], ticklabels=["0", "5", "10", "15", "20"], extend="max"); cv.cbar(i2, 117, yb, 22, "Inflation λ", [0.8, 1.2, 1.6, 2.0, 2.4], extend="max"); cv.cbar(i3, 150, yb, 22, "Replicates with a discovery (%)", [0, .5, 1], ticklabels=["0", "50", "100"])
H = b2[b2.ov >= .5]; print("f pairs", len(b2), "ov>=.5", len(H), "p05 %.3f %.3f lam %.2f %.2f anybh mean %.2f %.2f" % (H.p05_as.median(), H.p05_dd.median(), H.lam_as.median(), H.lam_dd.median(), H.anybh_as.mean(), H.anybh_dd.mean()), "rho(lam,ratio) %.2f" % b2[["lam_as", "ratio"]].corr(method="spearman").iloc[0, 1], "rho(lam,exp) %.2f" % b2[["lam_as", "lam_exp"]].corr(method="spearman").iloc[0, 1])
# ---------- g: parallel cohorts, per-gene statistics
T = pd.read_csv(FD + "f4g_t.tsv", sep="\t")
cv.tag(2, 177, "g", "Parallel cohorts: probe-set statistics in the two series")
for j, (colm, lab) in enumerate((("tV", "All arrays of GSE14333"), ("tN", "Arrays not shared"))):
    ax = cv.ax(11 + j * 38, 183, 28, 28); hb = ax.hexbin(T.tA, T[colm], gridsize=46, bins="log", cmap=SEQ_B if j else SEQ_O, mincnt=1, linewidths=0, extent=(-4.5, 4.5, -4.5, 4.5), rasterized=True)
    ax.axhline(0, color="black", lw=0.25); ax.axvline(0, color="black", lw=0.25); ax.set_xlim(-4.5, 4.5); ax.set_ylim(-4.5, 4.5); ax.set_xticks([-4, -2, 0, 2, 4]); ax.set_yticks([-4, -2, 0, 2, 4]); ax.set_aspect("equal")
    ax.set_xlabel("$\\mathit{t}$ in GSE17536"); ax.set_ylabel("$\\mathit{t}$ in GSE14333" if j == 0 else ""); rr = np.corrcoef(T.tA, T[colm])[0, 1]
    ax.text(0.0, 1.03, "%s · $\\mathit{r}$ = %.2f" % (lab, rr), transform=ax.transAxes, ha="left", va="bottom", fontsize=SM); print("g", lab, "r %.3f n %d" % (rr, len(T)))
# ---------- h: replicated genes
b3 = pd.read_csv(R + "b3_bypair.tsv", sep="\t"); b3["bin"] = np.digitize(b3.frac, BINS) - 1
cv.tag(88, 177, "h", "Parallel cohorts: probe sets “replicated” in the second series")
ax = cv.ax(108, 183, 69, 28); grid = np.linspace(0, 0.75, 400); groups = []; cols = []; base = []
for b in range(5):
    groups += [b3.loc[(b3.bin == b), "dd"].dropna().values, b3.loc[(b3.bin == b), "as"].dropna().values]; cols += [C["dd"], C["asis"]]; base += [b * 2.3, b * 2.3 + 1.0]
ridge(ax, groups, cols, grid, height=0.85, rug=0.0, base=base, bw=None, alpha=0.7)
ax.axvline(0.025, color="black", lw=0.3, ls=(0, (3, 2))); ax.set_xlim(0, 0.75); ax.set_ylim(-0.25, 5 * 2.3 - 0.2); ax.set_yticks([b * 2.3 + 0.9 for b in range(5)]); ax.set_yticklabels([BL[b] for b in range(5)]); print("h n per bin as/dd", [(len(groups[2 * b + 1]), len(groups[2 * b])) for b in range(5)])
ax.set_xticks([0, .15, .3, .45, .6, .75]); ax.set_xticklabels(["0", "15", "30", "45", "60", "75"]); ax.set_xlabel("Probe sets significant in the first series and again in the second (%)"); ax.set_ylabel("Duplicated arrays (%)", labelpad=2)
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
H3 = b3[b3.frac >= .5]; print("h n", len(b3), "as", b3["as"].notna().sum(), "dd", b3["dd"].notna().sum(), "frac>=.5 median as %.3f dd %.3f" % (H3["as"].median(), H3["dd"].median()), "frac>.75 as %.3f" % b3[b3.frac > .75]["as"].median())
cv.save(final="final" in sys.argv)
