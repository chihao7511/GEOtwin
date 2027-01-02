# Fig. 5: real outcomes, published models and the published record
import sys; sys.path.insert(0, "/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220/scripts")
from gtfig import *
from scipy.stats import wilcoxon, spearmanr
cv = Canvas(221, "Fig5"); fig = cv.fig
PRG = LinearSegmentedColormap.from_list("prg", ["#1B7837", "#7FBF7B", "#F7F7F7", "#AF8DC3", "#762A83"])
U = pd.read_csv(R + "u5b_bypair.tsv", sep="\t"); B = pd.read_csv(R + "b1b_bypair.tsv", sep="\t")
CL = [("CRC_Moffitt", "Colorectal, Moffitt"), ("PDAC", "Pancreatic"), ("BRCA_Uppsala", "Breast, Uppsala"), ("BRCA_Taiwan", "Breast, Taiwan"), ("CRC_France", "Colorectal, France"), ("AML", "AML"), ("BRCA_France", "Breast, France"), ("BRCA_Mainz", "Breast, Mainz"), ("LUNG_Toronto", "Lung, Toronto"), ("OV", "Ovarian")]
FAM = [("L", "LASSO"), ("R1", "Ridge"), ("R2", "Elastic net"), ("R3", "Forest"), ("R4", "Signature")]
W_ = B.pivot(index=["tr", "va"], columns="fam", values=["c_as", "c_dd", "d"]); W_.columns = ["%s_%s" % c for c in W_.columns]; T = U.merge(W_.reset_index(), on=["tr", "va"]).rename(columns={"c_as": "c_as_L", "c_dd": "c_dd_L", "d": "d_L"})
T["co"] = T.cluster.map({c: i for i, (c, _) in enumerate(CL)}); T = T.sort_values(["co", "frac"], ascending=[True, False]).reset_index(drop=True)
# ---------- a + b: heat map of C-index and aligned strip (copies vs new arrays)
cv.tag(2, 6, "a", "C-index under the two evaluations"); cv.tag(84, 6, "b", "Copies and new arrays")
rh, cw, x0, y0, gap = 1.72, 3.5, 27, 14, 0.9; ypos = []; y = y0
for c, (key, name) in enumerate(CL):
    n = int((T.co == c).sum()); ypos.append((y, n)); cv.text(x0 - 4.2, y + n * rh / 2 + 0.75, "%s (%d)" % (name, n), ha="right", fontsize=SM); y += n * rh + gap
yend = y - gap; nC = TwoSlopeNorm(0.5, 0.3, 0.95); nD = TwoSlopeNorm(0, -0.15, 0.4)
for c, (yy, n) in enumerate(ypos):
    sub = T[T.co == c]
    ax = cv.ax(x0 - 3, yy, 2, n * rh); ax.imshow(sub.frac.values[:, None], aspect="auto", cmap=SEQ_K, vmin=0, vmax=1, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks([])
    for j, (f, fn) in enumerate(FAM):
        ax = cv.ax(x0 + j * (3 * cw + 0.8), yy, 2 * cw, n * rh); imC = heat(ax, sub[["c_as_" + f, "c_dd_" + f]].values, DIV, norm=nC); ax.set_xticks([]); ax.set_yticks([])
        ax = cv.ax(x0 + j * (3 * cw + 0.8) + 2 * cw, yy, cw, n * rh); imD = heat(ax, sub[["d_" + f]].values, PRG, norm=nD); ax.set_xticks([]); ax.set_yticks([])
    ax = cv.ax(86, yy, 2 * cw, n * rh); heat(ax, sub[["c_dup", "c_new"]].values, DIV, norm=nC); ax.set_xticks([]); ax.set_yticks([])
    ax = cv.ax(95.5, yy, 13, n * rh); nd = (sub.n_va * sub.frac).values; nn = (sub.n_va * (1 - sub.frac)).values; yy_ = np.arange(n)
    ax.barh(yy_, nd, color=C["dup"], height=0.82, lw=0); ax.barh(yy_, nn, left=nd, color=C["new"], height=0.82, lw=0); ax.set_ylim(n - 0.5, -0.5); ax.set_xlim(0, 620); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    if c < len(CL) - 1: ax.spines["bottom"].set_visible(False); ax.set_xticks([])
    else: ax.set_xticks([0, 300, 600]); ax.set_xlabel("Validation arrays")
for j, (f, fn) in enumerate(FAM):
    xx = x0 + j * (3 * cw + 0.8); cv.text(xx + 1.5 * cw, y0 - 4.2, fn, ha="center", fontsize=SM)
    for k, c_ in enumerate((C["asis"], C["dd"])): fig.patches.append(Rectangle(((xx + k * cw + cw / 2 - 0.9) / W, 1 - (y0 - 1.0) / cv.H), 1.8 / W, 1.8 / cv.H, fc=c_, lw=0, transform=fig.transFigure))
    cv.text(xx + 2.5 * cw, y0 - 1.3, "Δ", ha="center", fontsize=SM)
for k, c_ in enumerate((C["dup"], C["new"])): fig.patches.append(Rectangle(((86 + k * cw + cw / 2 - 0.9) / W, 1 - (y0 - 1.0) / cv.H), 1.8 / W, 1.8 / cv.H, fc=c_, lw=0, transform=fig.transFigure))
cv.cbar(imC, 27, yend + 4.5, 26, "C-index", [0.3, 0.5, 0.7, 0.95]); cv.cbar(imD, 59, yend + 4.5, 20, "Δ, as-is minus de-duplicated", [-0.15, 0, 0.4], ticklabels=["−0.15", "0", "0.40"])
k = cv.ax(6, yend + 4.5, 14, 1.3); k.imshow(np.linspace(0, 1, 50)[None, :], aspect="auto", cmap=SEQ_K, vmin=0, vmax=1); k.set_yticks([]); k.set_xticks([0, 49]); k.set_xticklabels(["0", "100%"]); k.tick_params(length=1.5, width=0.3, labelsize=SM, pad=1); [s.set_linewidth(0.3) for s in k.spines.values()]; k.spines["top"].set_visible(True); k.spines["right"].set_visible(True); k.set_xlabel("Duplicated arrays", fontsize=SM, labelpad=1)
print("a rows", len(T), "cells", len(T) * 15, "rho(d,frac) LASSO %.2f" % spearmanr(T.d_L, T.frac)[0], "| b c_dup mean %.3f c_new mean %.3f n_new %d" % (T.c_dup.mean(), T.c_new.mean(), T.c_new.notna().sum()), "yend", yend)
cv.text(84, yend + 9.2, "$\\mathit{ρ}$ = %.2f, Δ against\nduplicated share (LASSO)" % spearmanr(T.d_L, T.frac)[0], fontsize=SM, va="top", linespacing=1.1)
# ---------- c: difference by cohort cluster
cv.tag(116, 6, "c", "Difference by cohort cluster")
ax = cv.ax(133, 12, 27, 34); CI = {"L": (0.1167, 0.0717, 0.1656), "R1": (0.1177, 0.0766, 0.1666), "R2": (0.1385, 0.0872, 0.1917), "R3": (0.1733, 0.1149, 0.2342), "R4": (0.0696, 0.0430, 0.0985)}
ccol = plt.get_cmap("tab10")
for j, (f, fn) in enumerate(FAM):
    G = T.groupby("co")["d_" + f].agg(["mean", "size"]); yj = j + np.linspace(-0.3, 0.3, len(G))
    ax.scatter(G["mean"], yj, s=3 + 1.6 * G["size"], c=[ccol(i) for i in G.index], linewidths=0.2, edgecolors="white", zorder=3, alpha=0.9)
    m, lo, hi = CI[f]; ax.plot([lo, hi], [j + 0.42] * 2, color="black", lw=0.9, zorder=4); ax.scatter([m], [j + 0.42], marker="D", s=9, c="black", zorder=5); ax.text(0.385, j + 0.05, "%.3f\n(%.3f–%.3f)" % (m, lo, hi), fontsize=SM, va="center", ha="left", linespacing=1.05)
    assert abs(G["mean"].mean() - m) < 2e-3, (f, G["mean"].mean(), m)
ax.axvline(0, color="black", lw=0.3, ls=(0, (3, 2))); ax.set_ylim(4.75, -0.6); ax.set_yticks(range(5)); ax.set_yticklabels([fn if fn != "Forest" else "Random forest" for f, fn in FAM]); ax.set_xlim(-0.03, 0.37); ax.set_xticks([0, 0.1, 0.2, 0.3]); ax.set_xlabel("C-index, as-is minus de-duplicated", x=0.6)
for i, (key, name) in enumerate(CL): cv.text(118 + (i % 2) * 31, 55 + (i // 2) * 2.9, "●", color=ccol(i), fontsize=SM); cv.text(120.3 + (i % 2) * 31, 55 + (i // 2) * 2.9, name, fontsize=SM)
# ---------- d: per-gene Cox z
Z = pd.read_csv(FD + "f5d_coxz.tsv", sep="\t"); cv.tag(116, 75, "d", "Probe-set Cox $\\mathit{z}$, training against validation series")
X = Z.groupby("i").apply(lambda d: pd.Series(dict(a=np.corrcoef(d.za, d.zv)[0, 1], n=np.corrcoef(d.za, d.zn)[0, 1])))
for j, (colm, lab, cm, key) in enumerate((("zv", "All arrays", SEQ_O, "a"), ("zn", "New arrays only", SEQ_B, "n"))):
    ax = cv.ax(122 + j * 30, 85, 26, 26); ax.hexbin(Z.za, Z[colm], gridsize=44, bins="log", cmap=cm, mincnt=1, linewidths=0, extent=(-6, 6, -6, 6), rasterized=True)
    ax.axhline(0, color="black", lw=0.25); ax.axvline(0, color="black", lw=0.25); ax.set_xlim(-6, 6); ax.set_ylim(-6, 6); ax.set_xticks([-4, 0, 4]); ax.set_yticks([-4, 0, 4]); ax.set_aspect("equal"); ax.set_xlabel("$\\mathit{z}$, training series"); ax.set_ylabel("$\\mathit{z}$, validation series" if j == 0 else "")
    ax.text(0.0, 1.03, "%s\nmean $\\mathit{r}$ = %.2f" % (lab, X[key].mean()), transform=ax.transAxes, ha="left", va="bottom", fontsize=SM, linespacing=1.1)
print("d pairs", len(X), "genes", len(Z), "mean r all %.3f new %.3f" % (X.a.mean(), X.n.mean()))
# ---------- e: published models
E = pd.read_csv(FD + "f5e_b8_boot.tsv", sep="\t"); E = E[E["all"].notna()].copy(); y1 = 128
NAME = {"n26 AML 6-gene Cox formula": ("AML, six-gene formula", 0), "n58 AML FHL1": ("AML", 0), "n43 breast 10-gene Cox formula": ("Breast, ten-gene formula", 0), "n18 periodontitis": ("Periodontitis", 1), "n46 periodontitis": ("Periodontitis", 1), "n21 sepsis": ("Paediatric sepsis", 1), "n36 UC 4-gene logistic": ("Colitis, four-gene formula", 1), "n29 UC hub genes": ("Colitis", 1), "n50 UC (validation GSE87466)": ("Colitis", 1)}
E["task"] = E.model.map(lambda m: NAME[m][1]); E["lab"] = [("%s · %s" % (NAME[m][0], f.replace("-", ", ")) if it == "formula" else "%s, %s · %s" % (NAME[m][0], it, f.replace("-", ", "))) for m, it, f in zip(E.model, E["item"], E.file)]
E["ord"] = E.model.map({m: i for i, m in enumerate(["n43 breast 10-gene Cox formula", "n58 AML FHL1", "n26 AML 6-gene Cox formula", "n18 periodontitis", "n46 periodontitis", "n21 sepsis", "n36 UC 4-gene logistic", "n29 UC hub genes", "n50 UC (validation GSE87466)"])}); E = E.sort_values(["task", "ord"], kind="stable").reset_index(drop=True)
cv.tag(2, y1, "e", "Published models on duplicated and on new arrays")
ax = cv.ax(50, y1 + 7, 30, 3.25 * len(E)); yy = np.arange(len(E)) + (E.task.values * 0.8)
for i, r in E.iterrows():
    for key, c, off in (("dup", C["dup"], -0.17), ("new", C["new"], 0.17)):
        if r[key] == r[key]:
            if r.get("lo_" + key) == r.get("lo_" + key): ax.plot([r["lo_" + key], r["hi_" + key]], [yy[i] + off] * 2, color=c, lw=0.7, zorder=2)
            ax.scatter([r[key]], [yy[i] + off], s=7, c=c, zorder=3, linewidths=0)
    ax.text(1.05, yy[i], "%d (%d)" % (r.n_dup, r.pos_dup), fontsize=SM, va="center", ha="left", color=C["dup"]); ax.text(1.27, yy[i], "%d (%d)" % (r.n_new, r.pos_new) if r.n_new > 0 else "0", fontsize=SM, va="center", ha="left", color="#4D4D4D")
ax.axvline(0.5, color="black", lw=0.3, ls=(0, (3, 2))); ax.set_xlim(0.35, 1.02); ax.set_ylim(yy.max() + 0.7, -0.7); ax.set_yticks(yy); ax.set_yticklabels(E.lab); ax.set_xticks([0.4, 0.6, 0.8, 1.0]); ax.set_xlabel("C-index (prognostic) or AUC (diagnostic)")
ax.text(1.05, -1.25, "Copies", fontsize=SM, color=C["dup"], ha="left", va="center"); ax.text(1.27, -1.25, "New", fontsize=SM, color="#4D4D4D", ha="left", va="center"); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
nt = int((E.task == 0).sum()); ax.axhline(nt - 0.5 + 0.4, color="black", lw=0.3, xmin=-1.6, clip_on=False); print("e rows", len(E), "prognostic", nt, "with interval new", int(E.lo_new.notna().sum()))
# ---------- f: three ulcerative colitis series
M = pd.read_csv(FD + "f5f_uc.tsv", sep="\t"); SER = ["GSE87466", "GSE87473", "GSE92415"]; cv.tag(104, y1, "f", "Array membership among three ulcerative colitis series")
mem = M.pivot_table(index="h", columns="gse", values="gsm", aggfunc="first").reindex(columns=SER); lab = M.groupby("h").label.first(); pat = mem.notna().astype(int); key = pat.GSE87466 * 4 + pat.GSE87473 * 2 + pat.GSE92415
order = pd.DataFrame({"k": key, "l": (lab == "control").astype(int)}).sort_values(["k", "l"], ascending=[False, False]).index; mem = mem.loc[order]
cat = np.zeros((3, len(mem)))
for i, s in enumerate(SER):
    for j, (h, row) in enumerate(mem.iterrows()):
        g = row[s]
        if g != g: cat[i, j] = 0
        else:
            others = [row[o] for o in SER if o != s and row[o] == row[o]]; cat[i, j] = 1 if not others else (2 if g in others else 3)
ax = cv.ax(124, y1 + 6.5, 53, 1.8); ax.imshow((lab.loc[order] == "control").astype(int).values[None, :], aspect="auto", cmap=ListedColormap(["#C7B8DD", "#3F007D"]), interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks([0]); ax.set_yticklabels(["Controls"])
ax = cv.ax(124, y1 + 9, 53, 9); ax.imshow(cat, aspect="auto", cmap=ListedColormap(["#FFFFFF", "#C8C8C8", "#4D4D4D", C["dup"]]), vmin=0, vmax=3, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(3)); ax.set_yticklabels(["%s (%d)" % (s, mem[s].notna().sum()) for s in SER])
for i in (0.5, 1.5): ax.axhline(i, color="white", lw=0.8)
ax.set_xlabel("%d distinct arrays" % len(mem), labelpad=2); xs = 103
for c_, t_ in (("#C8C8C8", "only here"), ("#4D4D4D", "same accession elsewhere"), (C["dup"], "other accession elsewhere")):
    fig.patches.append(Rectangle((xs / W, 1 - (y1 + 26.2) / cv.H), 1.8 / W, 1.8 / cv.H, fc=c_, lw=0, transform=fig.transFigure)); cv.text(xs + 2.6, y1 + 26, t_, fontsize=SM); xs += 5.5 + len(t_) * 0.98
print("f arrays", len(mem), "cells by cat", np.unique(cat, return_counts=True), "controls in GSE92415 that are in GSE87466:", int(((lab.loc[order] == "control") & mem.GSE92415.notna() & mem.GSE87466.notna()).sum()), "of", int(((lab.loc[order] == "control") & mem.GSE92415.notna()).sum()))
# ---------- g: within-paper comparison
D_ = pd.read_csv(R + "c4_paper_d_annot.tsv", sep="\t").sort_values("d", ascending=False).reset_index(drop=True); y2 = y1 + 37
cv.tag(104, y2, "g", "Within-paper difference in reported performance")
ax = cv.ax(124, y2 + 6, 53, 24); tc = {"diagnosis": C["diag"], "prognosis": C["prog"]}; ax.bar(np.arange(len(D_)), D_.d, color=[tc[t] for t in D_.task], width=0.82, lw=0); ax.axhline(0, color="black", lw=0.4)
ax.set_xlim(-0.6, len(D_) - 0.4); ax.set_xticks([]); ax.spines["bottom"].set_visible(False); ax.set_ylabel("Overlapping minus clean"); ax.set_ylim(-0.42, 0.45); ax.set_yticks([-0.4, -0.2, 0, 0.2, 0.4])
ci = boot_ci(D_.d.values, n=5000, seed=20261229); pw = wilcoxon(D_.d.values).pvalue; print("g n", len(D_), "mean %.4f CI %.4f %.4f" % (D_.d.mean(), ci[0], ci[1]), "pos", int((D_.d > 0).sum()), "neg", int((D_.d < 0).sum()), "wilcoxon", pw, D_.groupby("task").d.agg(["mean", "size"]).to_dict())
ax.text(0.99, 0.98, "Mean +0.037 (95%% CI 0.009–0.065)\n%d higher, %d lower; signed-rank %s" % ((D_.d > 0).sum(), (D_.d < 0).sum(), pfmt(pw)), transform=ax.transAxes, ha="right", va="top", fontsize=SM, linespacing=1.15)
ax.text(0.03, 0.2, "Diagnostic +%.3f (%d)" % (D_[D_.task == "diagnosis"].d.mean(), (D_.task == "diagnosis").sum()), transform=ax.transAxes, fontsize=SM, color=C["diag"]); ax.text(0.03, 0.08, "Prognostic −%.3f (%d)" % (abs(D_[D_.task == "prognosis"].d.mean()), (D_.task == "prognosis").sum()), transform=ax.transAxes, fontsize=SM, color=C["prog"])
yt = y2 + 31; nP = Normalize(0.5, 1.0)
for lab_, vals, cm, kw in (("Duplicated arrays", D_.frac.values, SEQ_K, dict(vmin=0, vmax=1)), ("Paired metrics", D_.nkeys.values, SEQ_G, dict(vmin=0, vmax=8)), ("Reported, overlapping", D_.ov_mean.values, SEQ_P, dict(norm=nP)), ("Reported, clean", D_.clean_mean.values, SEQ_P, dict(norm=nP))):
    a_ = cv.ax(124, yt, 53, 2.2); im_ = a_.imshow(vals[None, :], aspect="auto", cmap=cm, interpolation="nearest", **kw); frameless(a_); a_.set_xticks([]); a_.set_yticks([0]); a_.set_yticklabels([lab_]); yt += 2.6
    if lab_ == "Reported, clean": imP = im_
    if lab_ == "Paired metrics": imN = im_
a_.set_xlabel("%d papers, ordered by difference" % len(D_), labelpad=2); cv.cbar(imP, 124, yt + 5.5, 20, "Reported AUC or C-index", [0.5, 0.75, 1.0]); cv.cbar(imN, 154, yt + 5.5, 14, "Paired metrics", [0, 4, 8], extend="max")
cv.save(final="final" in sys.argv)
