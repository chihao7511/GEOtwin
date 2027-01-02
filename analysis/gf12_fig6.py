# Fig. 6: the GEOtwin index and command-line check
import sys; sys.path.insert(0, "/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220/scripts")
from gtfig import *
import json, re
cv = Canvas(189, "Fig6"); fig = cv.fig
def swatches(x, y, items):
    for c_, t_ in items:
        fig.patches.append(Rectangle((x / W, 1 - (y + 0.2) / cv.H), 1.8 / W, 1.8 / cv.H, fc=c_, lw=0, transform=fig.transFigure)); cv.text(x + 2.6, y, t_, fontsize=SM); x += 5.5 + len(t_) * 0.98
KC = {"affy": "#EF6548", "raw": "#4292C6", "rnaseq": "#41AB5D"}
# ---------- a: pairwise overlap among the series cited by one paper
O = pd.read_csv(FD + "f6a_overlap.tsv", sep="\t"); Mb = pd.read_csv(FD + "f6b_members.tsv", sep="\t", dtype={"pdat": str}); Mb["u"] = Mb.h.fillna(Mb.gsm); pdt = Mb.groupby("gse").pdat.first(); nser = Mb.groupby("gse").gsm.nunique(); ser = list(pdt.sort_values(kind="stable").index); ix = {s: i for i, s in enumerate(ser)}; n = len(ser)
Ma = np.full((n, n), np.nan); Mg = np.full((n, n), np.nan)
for r in O.itertuples():
    i, j = sorted((ix[r.a], ix[r.b])); mn = min(r.na, r.nb)
    if r.twin: Ma[i, j] = r.twin / mn
    if r.same: Mg[j, i] = r.same / mn
rh = 2.1; ya = 11; cv.tag(2, 6, "a", "Overlap among the %d series cited by one paper" % n)
ax = cv.ax(17, ya, rh * n, rh * n); ax.imshow(np.zeros((n, n)), cmap=ListedColormap(["#F4F4F4"]), aspect="auto"); imA = ax.imshow(Ma, cmap=bad(SEQ_O, (0, 0, 0, 0)), vmin=0, vmax=1, aspect="auto", interpolation="nearest"); imG = ax.imshow(Mg, cmap=bad(SEQ_K, (0, 0, 0, 0)), vmin=0, vmax=1, aspect="auto", interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(n)); ax.set_yticklabels(ser)
for i in range(1, n): ax.axhline(i - 0.5, color="white", lw=0.3); ax.axvline(i - 0.5, color="white", lw=0.3)
ax.plot([-0.5, n - 0.5], [-0.5, n - 0.5], color="#9A9A9A", lw=0.3); yb = ya + rh * n
cv.cbar(imA, 17, yb + 3, 24, "Different accession (%)", [0, .5, 1], ticklabels=["0", "50", "100"]); cv.cbar(imG, 48, yb + 3, 24, "Same accession (%)", [0, .5, 1], ticklabels=["0", "50", "100"])
print("a series", n, "pairs", len(O), "with different-accession copies", int((O.twin > 0).sum()), "with same accession", int((O.same > 0).sum()), "max ov_twin %.3f" % O.ov_twin.max(), "dates", pdt.min(), pdt.max())
# ---------- b: accessions the check flags for removal
us = list(dict.fromkeys(Mb.u)); ui = {u: k for k, u in enumerate(us)}; pres = np.zeros((n, len(us)), dtype=np.int8); cat = np.zeros((n, len(us)))
first = {}
for r in Mb.sort_values("pdat", kind="stable").itertuples():
    i = ix[r.gse]; k = ui[r.u]; pres[i, k] = 1; cat[i, k] = 3 if r.drop else 1
gs_of = Mb.groupby("u").gsm.nunique(); multi_same = Mb.groupby("u").apply(lambda d: d.gse.nunique() > d.gsm.nunique() or (d.groupby("gsm").gse.nunique() > 1).any(), include_groups=False)
for r in Mb.itertuples():
    i = ix[r.gse]; k = ui[r.u]
    if cat[i, k] == 1 and pres[:, k].sum() > 1: cat[i, k] = 2
key = sorted(range(len(us)), key=lambda k: tuple(-pres[:, k])); cat = cat[:, key]
cv.tag(79, 6, "b", "Accessions flagged for removal")
ax = cv.ax(80, ya, 98, rh * n); ax.imshow(cat, aspect="auto", cmap=ListedColormap(["#FFFFFF", "#C8C8C8", "#4D4D4D", C["dup"]]), vmin=0, vmax=3, interpolation="nearest", rasterized=True); frameless(ax); ax.set_xticks([]); ax.set_yticks([])
for i in range(1, n): ax.axhline(i - 0.5, color="white", lw=0.3)
ndrop = int(Mb["drop"].sum()); ax.set_xlabel("%s distinct arrays behind %s sample records, ordered by membership pattern" % (format(len(us), ","), format(len(Mb), ",")), labelpad=2); swatches(80, yb + 6.2, (("#C8C8C8", "in one series"), ("#4D4D4D", "kept, also elsewhere"), (C["dup"], "flagged, %s" % format(ndrop, ","))))
print("b distinct arrays", len(us), "accession records", len(Mb), "distinct GSM", Mb.gsm.nunique(), "flagged", ndrop, "cells", np.unique(cat, return_counts=True))
# ---------- c: index content by submission year
I = pd.read_csv(FD + "f6c_index.tsv", sep="\t"); I = I[I.y.notna()]; I["y"] = I.y.astype(int); yr = np.arange(2002, 2027); y2 = yb + 15; cv.tag(2, y2, "c", "Fingerprints in the index")
ax = cv.ax(14, y2 + 5, 46, 27); bot = np.zeros(len(yr))
for k, lab in (("affy", "Affymetrix CEL"), ("raw", "other array raw files"), ("rnaseq", "RNA-seq counts")):
    v = np.array([I[(I.kind == k) & (I.y == y)].n.sum() for y in yr]) / 1e3; ax.bar(yr, v, bottom=bot, color=KC[k], width=0.85, lw=0); bot += v
ax.set_xlim(2001.3, 2026.7); ax.set_xticks([2005, 2015, 2025]); ax.set_ylabel("Samples (thousands)"); ax.set_xlabel("Release year"); import sqlite3 as _sq; tot = pd.read_sql("select kind, count(*) n from fp group by kind", _sq.connect(P + "tool/geotwin.sqlite")).set_index("kind").n
for q, (k, lab) in enumerate((("affy", "Affymetrix CEL"), ("raw", "Other array raw files"), ("rnaseq", "RNA-seq counts"))): ax.text(0.03, 0.97 - 0.12 * q, "■", color=KC[k], transform=ax.transAxes, va="top", fontsize=SM); ax.text(0.10, 0.97 - 0.12 * q, "%s, %s" % (lab, format(int(tot[k]), ",")), transform=ax.transAxes, va="top", fontsize=SM)
print("c", tot.to_dict(), "years", I.y.min(), I.y.max())
# ---------- d: replay of every paper through the check
Rr = pd.read_csv(FD + "f6_replay.tsv", sep="\t", dtype={"pmid": str}); fl = Rr[Rr.tool | Rr.ref]; cv.tag(68, y2, "d", "Replay of %s papers" % format(len(Rr), ","))
ax = cv.ax(79, y2 + 5, 27, 27); hb = ax.hexbin(fl.ref_ov, fl.tool_ov, gridsize=34, bins="log", cmap=SEQ_B, mincnt=1, linewidths=0, extent=(0, 1, 0, 1), rasterized=True); ax.plot([0, 1], [0, 1], color="black", lw=0.3, ls=(0, (3, 2))); ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 1.03); ax.set_xticks([0, .5, 1]); ax.set_xticklabels(["0", "50", "100"]); ax.set_yticks([0, .5, 1]); ax.set_yticklabels(["0", "50", "100"]); ax.set_xlabel("Largest overlap, analysis (%)"); ax.set_ylabel("Largest overlap, tool (%)")
M60 = pd.read_csv(R + "a2_manual60.tsv", sep="\t", dtype={"pmid": str}).merge(Rr[["pmid", "tool_ov"]], on="pmid", how="left"); ax.scatter(M60.max_ov.clip(upper=1), M60.tool_ov, s=5, facecolors="none", edgecolors="black", linewidths=0.35, zorder=4)
cm_ = np.array([[(Rr.tool & Rr.ref).sum(), (Rr.tool & ~Rr.ref).sum()], [(~Rr.tool & Rr.ref).sum(), (~Rr.tool & ~Rr.ref).sum()]]); a2 = cv.ax(121, y2 + 9, 16, 10); a2.imshow(np.log10(cm_ + 1), cmap=SEQ_B, vmin=0, vmax=6, aspect="auto"); frameless(a2); a2.set_xticks([0, 1]); a2.set_xticklabels(["yes", "no"]); a2.set_yticks([0, 1]); a2.set_yticklabels(["yes", "no"]); a2.xaxis.tick_top(); a2.tick_params(length=0); a2.set_ylabel("Tool"); a2.set_title("Analysis", fontsize=BASE, pad=9)
for i in range(2):
    for j in range(2): a2.text(j, i, format(int(cm_[i, j]), ","), ha="center", va="center", fontsize=SM, color="white" if cm_[i, j] > 3000 else "black")
cv.text(113, y2 + 24, "%.2f ms per paper (median)\n%d papers read in full text,\nlargest difference %.3f" % (Rr.ms.median(), len(M60), (M60.tool_ov - M60.max_ov.clip(upper=1)).abs().max()), fontsize=SM, va="top", linespacing=1.15)
print("d", cm_.tolist(), "flagged by either", len(fl), "|diff|>0.05 among both: %d" % ((fl.tool_ov - fl.ref_ov).abs() > 0.05).sum(), "manual n", len(M60), "max abs diff %.3f" % (M60.tool_ov - M60.max_ov.clip(upper=1)).abs().max())
# ---------- e: query time
GB = [(2, 2, "2"), (3, 3, "3"), (4, 4, "4"), (5, 9, "5–9"), (10, 19, "10–19"), (20, 10 ** 6, "≥20")]; cv.tag(142, y2, "e", "Query time"); ax = cv.ax(155, y2 + 5, 22, 27); grid = np.linspace(-1.6, 4.8, 300); grp = [np.log10(Rr[(Rr.n >= a) & (Rr.n <= b)].ms.values) for a, b, _ in GB]
ridge(ax, grp, ["#9ECAE1"] * len(GB), grid, height=1.5, bw=0.12, alpha=0.9, q=True); ax.set_yticks(range(len(GB))); ax.set_yticklabels([l for _, _, l in GB]); ax.set_ylim(-0.3, len(GB) + 0.9); ax.set_xlim(-1.3, 4.6); ax.set_xticks([-1, 1, 3]); ax.set_xticklabels(["0.1", "10", "1,000"]); ax.set_xlabel("Time per paper (ms)"); ax.set_ylabel("Series cited"); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
print("e", [(l, len(v), "%.2f" % (10 ** np.median(v))) for (_, _, l), v in zip(GB, grp)], "max ms %.0f" % Rr.ms.max(), "total s %.1f" % (Rr.ms.sum() / 1000))
# ---------- f: most-cited series that have a twin
Tt = pd.read_csv(FD + "f6f_series.tsv", sep="\t").head(40).reset_index(drop=True); y3 = y2 + 45; cv.tag(2, y3, "f", "Most-cited series that have a twin"); SH = {"colorectal cancer": "colorectal", "lung cancer": "lung", "pancreatic cancer": "pancreas", "breast cancer": "breast", "ovarian cancer": "ovary", "leukaemia/lymphoma/myeloma": "haematological", "liver cancer": "liver", "gastric/oesophageal cancer": "gastric", "glioma": "glioma", "prostate/bladder/kidney cancer": "urological", "other cancer": "other cancer", "rheumatic/autoimmune": "rheumatic", "COPD/asthma/airway": "airway", "diabetes/kidney/transplant": "kidney", "head and neck cancer": "head and neck", "inflammatory bowel disease": "bowel", "skin": "skin", "sarcoma": "sarcoma", "periodontitis": "periodontitis", "sepsis": "sepsis", "liver disease (non-cancer)": "liver disease", "neuro/psychiatric": "neurological", "cardiovascular/PAH": "cardiovascular", "unclassified": "unclassified", "reproductive": "reproductive", "muscle": "muscle"}
mxp = Tt.papers.max() * 1.02
for h in range(2):
    d = Tt.iloc[h * 20:(h + 1) * 20]; x0 = 2 + h * 90; yy = np.arange(len(d))
    ax = cv.ax(x0 + 33, y3 + 5, 29, rh * 20); ax.barh(yy, d.papers, color="#CFCFCF", height=0.78, lw=0); ax.barh(yy, d.co_used, color=C["dup"], height=0.78, lw=0); ax.set_ylim(19.5, -0.5); ax.set_xlim(0, mxp); ax.set_yticks(yy); ax.set_yticklabels(["%s · %s · %d" % (s, SH.get(ds, ds), y_) for s, ds, y_ in zip(d.gse, d.disease, d.year)]); ax.tick_params(axis="y", length=0); ax.set_xlabel("Papers citing it"); ax.set_xticks([0, 500, 1000]); comma(ax, "x")
    a1 = cv.ax(x0 + 64.5, y3 + 5, 9, rh * 20); a1.barh(yy, np.ones(len(d)), color="#EFEFEF", height=0.78, lw=0); a1.barh(yy, d.ndup / d.n, color="#4D4D4D", height=0.78, lw=0); a1.set_ylim(19.5, -0.5); a1.set_xlim(0, 1); a1.set_yticks([]); a1.set_xticks([0, 1]); a1.set_xticklabels(["0", "100"]); a1.set_xlabel("Arrays with\na copy (%)", linespacing=1.0); a1.spines["left"].set_visible(False)
    a3 = cv.ax(x0 + 77.5, y3 + 5, 8, rh * 20); a3.scatter(d.partners, yy, s=5, c="#54278F", linewidths=0, zorder=3, clip_on=False); a3.set_ylim(19.5, -0.5); a3.set_xlim(0, 10); a3.set_yticks([]); a3.set_xticks([1, 5, 9]); a3.set_xlabel("Twin\nseries", linespacing=1.0); a3.spines["left"].set_visible(False)
    for q in yy: a3.axhline(q, color="#E6E6E6", lw=0.3, zorder=0)
swatches(64, y3, ((C["dup"], "papers that also use one of its twins"),)); print("f rows", len(Tt), "papers range", int(Tt.papers.min()), int(Tt.papers.max()), "co-used share median %.3f" % (Tt.co_used / Tt.papers).median(), "partners max", int(Tt.partners.max()), "diseases", sorted(set(Tt.disease)))
cv.save(final="final" in sys.argv)
