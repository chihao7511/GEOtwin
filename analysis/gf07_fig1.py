# Fig. 1: duplication in the archive
import sys; sys.path.insert(0, "/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220/scripts")
from gtfig import *
import json, collections, networkx as nx
cv = Canvas(233, "Fig1"); fig = cv.fig
CAT = ListedColormap(["#FFFFFF", "#C8C8C8", "#4D4D4D", C["dup"]])
def swatches(x, y, items, step=None):
    for c_, t_ in items:
        fig.patches.append(Rectangle((x / W, 1 - (y + 0.2) / cv.H), 1.8 / W, 1.8 / cv.H, fc=c_, lw=0, transform=fig.transFigure)); cv.text(x + 2.6, y, t_, fontsize=SM); x += (step or (5.5 + len(t_) * 0.98))
# ---------- a: 15 colorectal series
Mb = pd.read_csv(FD + "f1a_members.tsv", sep="\t"); yr = Mb.groupby("gse").year.first(); nn = Mb.groupby("gse").gsm.nunique(); ser = list(yr.sort_values(kind="stable").index)
gs = Mb.groupby("h").apply(lambda d: {s: set(d.gsm[d.gse == s]) for s in d.gse.unique()}, include_groups=False); hs = list(gs.index)
pres = np.array([[1 if s in gs[h] else 0 for h in hs] for s in ser]); o = np.lexsort(tuple(pres[::-1]) + (-pres.sum(0),))[::1]
key = sorted(range(len(hs)), key=lambda j: (-pres[:, j].sum() if False else 0, tuple(-pres[:, j])))
cat = np.zeros((len(ser), len(hs)))
for i, s in enumerate(ser):
    for jj, j in enumerate(key):
        m = gs[hs[j]]
        if s not in m: continue
        oth = [m[t] for t in m if t != s]; cat[i, jj] = 1 if not oth else (2 if any(m[s] & x for x in oth) and not any(not (m[s] & x) for x in oth) else 3)
cv.tag(2, 6, "a", "Arrays shared among 15 colorectal cancer series")
ax = cv.ax(34, 10, 143, 30); ax.imshow(cat, aspect="auto", cmap=CAT, vmin=0, vmax=3, interpolation="nearest", rasterized=True); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(len(ser))); ax.set_yticklabels(["%s · %d · %d" % (s, yr[s], nn[s]) for s in ser])
for i in range(1, len(ser)): ax.axhline(i - 0.5, color="white", lw=0.5)
ax.set_xlabel("%d distinct arrays, ordered by membership pattern" % len(hs), labelpad=2); swatches(84, 6, (("#C8C8C8", "only here"), ("#4D4D4D", "same accession elsewhere"), (C["dup"], "other accession elsewhere")))
print("a series", len(ser), "distinct arrays", len(hs), "cells", np.unique(cat, return_counts=True), "memberships", int(pres.sum()))
# ---------- b: share of arrays with a copy elsewhere, per series
S = pd.read_csv(FD + "f1_series_affy.tsv", sep="\t"); S = S[S.year >= 2003]; S["sh"] = S.ndup / S.n; J = json.load(open(R + "b4c_summary.json"))
def bin2d(S):
    yb = np.where(S.sh == 0, 0, np.minimum(np.ceil(S.sh * 10), 10)).astype(int); H = np.zeros((11, 24))
    for y_, b_ in zip(S.year, yb):
        if 2003 <= y_ <= 2026: H[b_, y_ - 2003] += 1
    return H
def panel2d(x, y, w, h, S, cmap, rate=None, ylabel=True, cbx=None):
    H = bin2d(S); H[H == 0] = np.nan
    if rate is not None:
        a0 = cv.ax(x, y, w, 6); a0.bar(np.arange(24), [100 * r for r in rate], color="#4D4D4D", width=0.8, lw=0); a0.set_xlim(-0.5, 23.5); a0.set_xticks([]); a0.set_ylim(0, 32); a0.set_yticks([0, 30]); a0.set_ylabel("Arrays\n(%)", rotation=0, ha="right", va="center", labelpad=3, linespacing=1.0); y += 7.2; h -= 7.2
    ax = cv.ax(x, y, w, h); im = ax.imshow(H, aspect="auto", origin="lower", cmap=bad(cmap, "#FFFFFF"), norm=LogNorm(1, np.nanmax(H)), interpolation="nearest"); ax.set_xticks([2, 7, 12, 17, 22]); ax.set_xticklabels(["2005", "2010", "2015", "2020", "2025"]); ax.set_yticks([0, 1, 5.5, 10]); ax.set_yticklabels(["0", ">0", "50", "100"] if ylabel else [])
    ax.axhline(0.5, color="black", lw=0.3); ax.set_xlabel("Submission year"); [s.set_visible(True) for s in ax.spines.values()]; [s.set_linewidth(0.4) for s in ax.spines.values()]
    if ylabel: ax.set_ylabel("Arrays with a copy\nelsewhere (%)", linespacing=1.05)
    return ax, im, y + h
cv.tag(2, 52, "b", "Share of arrays with a copy elsewhere, per series")
rate = [J["arrays_by_first_year"][str(y_)][2] for y_ in range(2003, 2027)]; ax, im, yb_ = panel2d(13, 56, 44, 41, S, SEQ_O, rate); cv.cbar(im, 13, yb_ + 8.2, 18, "Series", [1, 10, 100, 1000], ticklabels=["1", "10", "100", "1,000"])
cv.text(37, yb_ + 9.8, "%.1f%% of %s arrays" % (100 * J["arrays"]["rate"], format(J["arrays"]["in_evaluable_series"], ",")), fontsize=SM); print("b series", len(S), "any dup %.3f" % (S.ndup > 0).mean())
# ---------- c: overlap by number of shared arrays
A = pd.read_csv(R + "b4c_pairs_annot.tsv", sep="\t"); Dc = pd.read_csv(R + "b4_declared.tsv", sep="\t")[["g1", "g2", "declared"]]; A = A.merge(Dc, on=["g1", "g2"], how="left"); print("c declared missing", int(A.declared.isna().sum()), "declared", int((A.declared == True).sum()), "n distribution", A.n.describe().round(1).to_dict()); A["declared"] = A.declared.fillna(False).astype(bool)
NB = [1, 5, 20, 50, 200, 10 ** 9]; NL = ["<5", "5–19", "20–49", "50–199", "≥200"]; A["nb"] = np.digitize(A.n, NB) - 1
cv.tag(66, 52, "c", "Overlap of twin series pairs, by shared arrays")
ax = cv.ax(76, 58, 44, 39); grid = np.linspace(0, 1, 200); rng = np.random.default_rng(3)
for b in range(5):
    v = A[A.nb == b]; halfviolin(ax, v.ov.values, b + 0.05, "#9E9E9E", grid, side=1, width=0.4, bw=0.05)
    for d_, c_ in ((False, C["undecl"]), (True, C["decl"])):
        vv = v[v.declared == d_]; ax.scatter(b - 0.05 - rng.uniform(0, 0.36, len(vv)), vv.ov, s=1.0, c=c_, linewidths=0, alpha=0.6 if not d_ else 0.9, zorder=3 if d_ else 2, rasterized=True)
    ax.text(b, 1.045, format(len(v), ","), ha="center", va="bottom", fontsize=SM)
ax.set_xticks(range(5)); ax.set_xticklabels(NL); ax.set_xlim(-0.55, 4.6); ax.set_ylim(-0.02, 1.04); ax.set_yticks([0, .25, .5, .75, 1]); ax.set_yticklabels(["0", "25", "50", "75", "100"]); ax.set_xlabel("Arrays shared by the two series"); ax.set_ylabel("Overlap, share of the smaller series (%)")
swatches(76, 107, ((C["decl"], "declared in GEO"), (C["undecl"], "not declared"))); print("c pairs", len(A), "per bin", A.groupby("nb").size().tolist(), "ov>=.5", int((A.ov >= .5).sum()), "ov>=.9", int((A.ov >= .9).sum()))
# ---------- d: submission years of the two series
cv.tag(128, 52, "d", "Submission years of the two series")
Hy = np.zeros((24, 24)); ya = np.minimum(A.y1, A.y2).clip(2003, 2026) - 2003; yb2 = np.maximum(A.y1, A.y2).clip(2003, 2026) - 2003
for i, j in zip(ya, yb2): Hy[i, j] += 1
Hy[Hy == 0] = np.nan; ax = cv.ax(138, 57, 39, 39); im = ax.imshow(Hy, aspect="equal", origin="lower", cmap=bad(SEQ_P, "#FFFFFF"), norm=LogNorm(1, np.nanmax(Hy)), interpolation="nearest"); [s.set_visible(True) for s in ax.spines.values()]; [s.set_linewidth(0.4) for s in ax.spines.values()]
ax.set_xticks([2, 7, 12, 17, 22]); ax.set_xticklabels(["2005", "2010", "2015", "2020", "2025"]); ax.set_yticks([2, 7, 12, 17, 22]); ax.set_yticklabels(["2005", "2010", "2015", "2020", "2025"]); ax.set_xlabel("Later series"); ax.set_ylabel("Earlier series")
gap = (A.y1 - A.y2).abs(); ax.text(0.04, 0.96, "Median gap %d years\n%d pairs in the same year" % (gap.median(), (gap == 0).sum()), transform=ax.transAxes, ha="left", va="top", fontsize=SM, linespacing=1.15); cv.cbar(im, 138, 105.2, 22, "Series pairs", [1, 10, 100], ticklabels=["1", "10", "100"])
# ---------- e: duplication network
cv.tag(2, 117, "e", "Duplication network")
G = nx.Graph(); size = {}
for r in A.itertuples(): G.add_edge(r.g1, r.g2, sc=bool(r.share_contributor), dis=r.disease); size[r.g1] = r.n1; size[r.g2] = r.n2
DG = [("COPD/asthma/airway", "Airway disease", "#1F77B4"), ("leukaemia/lymphoma/myeloma", "Haematological cancer", "#D62728"), ("breast cancer", "Breast cancer", "#E377C2"), ("diabetes/kidney/transplant", "Diabetes, kidney, transplant", "#2CA02C"), ("colorectal cancer", "Colorectal cancer", "#FF7F0E"), ("lung cancer", "Lung cancer", "#17BECF"), ("rheumatic/autoimmune", "Rheumatic, autoimmune", "#9467BD")]; dcol = {k: c for k, _, c in DG}
ndis = {n: collections.Counter(d["dis"] for _, _, d in G.edges(n, data=True)).most_common(1)[0][0] for n in G}
comps = sorted(nx.connected_components(G), key=len, reverse=True); boxes = []
for ci, cset in enumerate(comps):
    H_ = G.subgraph(cset); n = len(cset)
    if n == 2: pos = {k: (v, 0.5) for k, v in zip(sorted(cset), (0.22, 0.78))}; s = 1.25
    else:
        pos = nx.spring_layout(H_, seed=7, k=1.6 / np.sqrt(n), iterations=200 if n > 10 else 80); xy = np.array(list(pos.values())); mn = xy.min(0); rg = np.maximum(xy.max(0) - mn, 1e-6); pos = {k: ((v - mn) / rg * 0.84 + 0.08) for k, v in pos.items()}; s = 1.15 * np.sqrt(n) + 0.5
    boxes.append((s, pos, cset))
def pack(Wd):
    x = y = rowh = 0; out = []
    for s, pos, cset in boxes:
        if x + s > Wd: x = 0; y += rowh; rowh = 0
        out.append((x, y, s)); x += s; rowh = max(rowh, s)
    return out, y + rowh
target = 86 / 44; Wd = 30
for _ in range(60):
    out, Ht = pack(Wd)
    if Wd / Ht < target: Wd *= 1.03
    else: break
ax = cv.ax(3, 122, 86, 45); P_ = {}
for (x, y, s), (_, pos, cset) in zip(out, boxes):
    for k, v in pos.items(): P_[k] = (x + v[0] * s, -(y + v[1] * s))
segs = [[P_[a], P_[b]] for a, b in G.edges()]; ecol = ["#B0B0B0" if d["sc"] else "#111111" for _, _, d in G.edges(data=True)]
ax.add_collection(LineCollection(segs, colors=ecol, linewidths=0.22, zorder=1)); nodes = list(G); ax.scatter([P_[n][0] for n in nodes], [P_[n][1] for n in nodes], s=[max(0.6, 0.02 * size[n]) for n in nodes], c=[dcol.get(ndis[n], "#9A9A9A") for n in nodes], linewidths=0, zorder=2, alpha=0.9)
ax.set_xlim(-0.3, Wd + 0.3); ax.set_ylim(-Ht - 0.3, 1.6); frameless(ax); ax.set_xticks([]); ax.set_yticks([])
for ci in range(6):
    x, y, s = out[ci]; ax.text(x + s / 2, -y + 0.15, "%d" % len(boxes[ci][2]), ha="center", va="bottom", fontsize=SM)
xs = 3; yl = 171.5
for i, (k, name, c_) in enumerate(DG + [("", "Other", "#9A9A9A")]): cv.text(3 + (i % 3) * 30, yl + (i // 3) * 2.9, "●", color=c_, fontsize=SM); cv.text(5.2 + (i % 3) * 30, yl + (i // 3) * 2.9, name, fontsize=SM)
print("e nodes", G.number_of_nodes(), "edges", G.number_of_edges(), "components", len(comps), "largest", len(comps[0]), "shared contributor %.3f" % np.mean([d["sc"] for _, _, d in G.edges(data=True)]), "pairs-only components", sum(len(c) == 2 for c in comps))
# ---------- f: from overlap to co-use (alluvial)
cv.tag(96, 117, "f", "From overlap to co-use")
A["k0"] = np.digitize(A.ov, [0.5, 0.9]); A["k1"] = (~A.share_contributor.astype(bool)).astype(int); A["k2"] = (~A.declared).astype(int); A["k3"] = np.digitize(A.papers, [1, 5, 20])
LV = [("Overlap", ["<50%", "50–90%", "≥90%"]), ("Shared contributor", ["yes", "no"]), ("Declared", ["yes", "no"]), ("Papers using both", ["0", "1–4", "5–19", "≥20"])]; FC = ["#C7E9E4", "#41B6A6", "#00695C"]
ax = cv.ax(100, 124, 76, 52); tot = len(A); padv = 0.035 * tot; bw = 0.07; paths = A.groupby(["k0", "k1", "k2", "k3"]).size().reset_index(name="n")
def ypos(k):
    cats = sorted(paths["k%d" % k].unique()); y = 0; node = {}
    for c_ in cats: n = paths.loc[paths["k%d" % k] == c_, "n"].sum(); node[c_] = (y, n); y += n + padv
    return node
nodes_ = [ypos(k) for k in range(4)]
for k in range(4):
    for c_, (y, n) in nodes_[k].items():
        ax.add_patch(Rectangle((k - bw / 2, y), bw, n, fc="#333333" if k else FC[c_], lw=0, zorder=3)); lab = "%s  %s" % (LV[k][1][c_], format(int(n), ","))
        if k < 3: ax.text(k + bw / 2 + 0.03, y + n / 2, lab, fontsize=SM, va="center", ha="left", zorder=5, bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.75))
        else: ax.text(k - bw / 2 - 0.03, y + n / 2, lab, fontsize=SM, va="center", ha="right", zorder=5, bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.75))
    ax.text(k, -0.045 * tot, LV[k][0], ha="center" if 0 < k < 3 else ("left" if k == 0 else "right"), va="bottom", fontsize=SM)
for k in range(3):
    offL = {c_: y for c_, (y, n) in nodes_[k].items()}; offR = {c_: y for c_, (y, n) in nodes_[k + 1].items()}
    p = paths.copy(); p["oL"] = 0.0; p["oR"] = 0.0
    for idx in p.sort_values(["k%d" % k, "k%d" % (k + 1), "k0", "k1", "k2", "k3"]).index: c_ = p.at[idx, "k%d" % k]; p.at[idx, "oL"] = offL[c_]; offL[c_] += p.at[idx, "n"]
    for idx in p.sort_values(["k%d" % (k + 1), "k%d" % k, "k0", "k1", "k2", "k3"]).index: c_ = p.at[idx, "k%d" % (k + 1)]; p.at[idx, "oR"] = offR[c_]; offR[c_] += p.at[idx, "n"]
    t = np.linspace(0, 1, 30); sm = 3 * t ** 2 - 2 * t ** 3
    for r in p.itertuples():
        x = k + bw / 2 + t * (1 - bw); y0_ = r.oL + (r.oR - r.oL) * sm; ax.fill_between(x, y0_, y0_ + r.n, color=FC[r.k0], alpha=0.62, lw=0, zorder=1)
ax.set_xlim(-0.06, 3.06); ax.set_ylim(tot + 3 * padv + 5, -0.12 * tot); frameless(ax); ax.set_xticks([]); ax.set_yticks([])
print("f paths", len(paths), "levels", [{LV[k][1][c_]: int(n) for c_, (y, n) in nodes_[k].items()} for k in range(4)], "max papers", int(A.papers.max()))
# ---------- g: other platforms
O = pd.read_csv(FD + "f1g_series_other.tsv", sep="\t"); O["sh"] = O.ndup / O.n; LG = {l.split()[0]: (int(l.split()[2]), int(l.split()[6])) for l in open(P + "logs/gf06.log") if l.startswith(("raw samples", "rnaseq samples"))}; B10 = json.load(open(R + "b10_summary.json"))["all_types"]
cv.tag(2, 184, "g", "Other platforms, same measure")
for j, (kind, lab, cm, txt) in enumerate((("raw", "Non-Affymetrix arrays", SEQ_B, "%.1f%% of %s samples" % (100 * LG["raw"][1] / LG["raw"][0], format(LG["raw"][0], ","))), ("rnaseq", "Bulk RNA-seq", SEQ_G, "%.1f%% of %s samples" % (100 * LG["rnaseq"][1] / LG["rnaseq"][0], format(LG["rnaseq"][0], ","))))):
    Sx = O[O.kind == kind]; ax, im, yb_ = panel2d(13 + j * 44, 194, 36, 22, Sx, cm, None, ylabel=(j == 0)); nsm = int(Sx.n.sum()); nd_ = int(Sx.ndup.sum())
    ax.text(0.0, 1.04, "%s\n%s" % (lab, txt or "%.1f%% of series-sample records" % (100 * nd_ / nsm)), transform=ax.transAxes, fontsize=SM, va="bottom", linespacing=1.1); mx = np.nanmax(bin2d(Sx)); tk = [1, 100, 10000] if mx > 3000 else [1, 10, 100]; cv.cbar(im, 13 + j * 44, yb_ + 8.2, 22, "Series", tk, ticklabels=[format(t_, ",") for t_ in tk]); print("g", kind, "series", len(Sx), "records", nsm, "dup", nd_, "%.4f" % (nd_ / nsm))
# ---------- h: non-Affymetrix twin pairs
Bp = pd.read_csv(R + "b10_pairs_annot.tsv", sep="\t").sort_values("ov", ascending=False).reset_index(drop=True); cv.tag(104, 184, "h", "Twin series pairs on non-Affymetrix arrays")
MK = {"Agilent": "#1F77B4", "Illumina": "#FF7F0E", "NanoString": "#2CA02C"}; MK["Other"] = "#9467BD"; mk = [MK.get(m, MK["Other"]) for m in Bp.maker1]; sm_ = np.minimum(Bp.n1, Bp.n2); lg = np.maximum(Bp.n1, Bp.n2); un = Bp.n1 + Bp.n2 - Bp.n; sh = Bp.n / un; us = (sm_ - Bp.n).clip(lower=0) / un; ul = 1 - sh - us; xx = np.arange(len(Bp))
a0 = cv.ax(119, 192, 58, 7); a0.bar(xx, Bp.n, color=mk, width=0.85, lw=0); a0.set_yscale("log"); a0.set_xlim(-0.6, len(Bp) - 0.4); a0.set_xticks([]); a0.set_ylabel("Shared\nsamples", rotation=0, ha="right", va="center", labelpad=3, linespacing=1.0); a0.set_yticks([1, 10, 100]); a0.set_yticklabels(["1", "10", "100"]); a0.minorticks_off()
ax = cv.ax(119, 201, 58, 17); ax.bar(xx, sh, color=mk, width=0.85, lw=0); ax.bar(xx, us, bottom=sh, color="#6E6E6E", width=0.85, lw=0); ax.bar(xx, ul, bottom=sh + us, color="#D0D0D0", width=0.85, lw=0); ax.set_xlim(-0.6, len(Bp) - 0.4); ax.set_ylim(0, 1); ax.set_xticks([]); ax.set_yticks([0, .5, 1]); ax.set_yticklabels(["0", "50", "100"]); ax.set_ylabel("Share of all samples\nin the pair (%)", linespacing=1.05)
ax.set_xlabel("%d series pairs, ordered by overlap" % len(Bp), labelpad=2); vc = Bp.maker1.value_counts(); xs = 104
vo = {m: int(vc.get(m, 0)) for m in ("Agilent", "Illumina", "NanoString")}; vo["Other"] = len(Bp) - sum(vo.values())
for m, st in (("Agilent", 18), ("Illumina", 18), ("NanoString", 21), ("Other", 0)): cv.text(xs, 189.3, "■", color=MK[m], fontsize=SM); cv.text(xs + 2.2, 189.3, "%s %d" % (m, vo[m]), fontsize=SM); xs += st
print("h pairs", len(Bp), vc.to_dict(), "ov>=.5", int((Bp.ov >= .5).sum()), "maker mismatch", int((Bp.maker1 != Bp.maker2).sum()))
cv.save(final="final" in sys.argv)
