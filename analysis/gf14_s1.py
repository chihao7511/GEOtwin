# Fig. S1: validation of the fingerprint, process results and negative results
import sys; sys.path.insert(0, "/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220/scripts")
from gtfig import *
import json, re, os, collections
argv0 = list(sys.argv); cv = Canvas(164, "FigS1"); fig = cv.fig
def swatches(x, y, items):
    for c_, t_ in items:
        fig.patches.append(Rectangle((x / W, 1 - (y + 0.2) / cv.H), 1.8 / W, 1.8 / cv.H, fc=c_, lw=0, transform=fig.transFigure)); cv.text(x + 2.6, y, t_, fontsize=SM); x += 5.5 + len(t_) * 0.98
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return c - h, c + h
# ---------- a: whole-file comparisons
rd_ = lambda f: pd.read_csv(R + f, sep="\t"); T1 = rd_("a1_gb.tsv"); T2 = rd_("b4_gb.tsv"); T3 = rd_("b4_gc_fullcmp.tsv"); T4 = rd_("b10_r1.tsv"); T5 = rd_("b10_r1_all.tsv"); T6 = rd_("u4b_md5.tsv"); B5 = json.load(open(R + "b5_summary.json"))["whole_file_fp"]
def code(same, whole=None): return [2 if (w is None or bool(w)) and s else (1 if s else 0) for s, w in zip(same, whole if whole is not None else [None] * len(same))]
rows = [("Affymetrix, first batch", code(T1.same == 1)), ("Affymetrix, archive-wide batch", code(T2.same == 1)), ("Affymetrix, scan-time conflicts", code(T3.same == 1)), ("Other arrays, binary formats", code(T4.data_identical.astype(bool), T4.whole_identical)), ("Other arrays, all formats", code(T5.data_identical.astype(bool), T5.whole_identical)), ("Checksum of whole CEL files", code(T6.same == 1, T6.md5_same))]
cv.tag(2, 6, "a", "File-level comparison of sampled fingerprint matches"); Mt = np.array([r[1] for r in rows], float); ax = cv.ax(46, 11, 70, 2.3 * len(rows)); ax.imshow(Mt, aspect="auto", cmap=ListedColormap([C["dup"], "#9ECAE1", "#08519C"]), vmin=0, vmax=2, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(len(rows))); ax.set_yticklabels(["%s · %d/%d" % (r[0], sum(v > 0 for v in r[1]), len(r[1])) for r in rows])
for i in range(1, len(rows)): ax.axhline(i - 0.5, color="white", lw=0.6)
for j in range(1, 60): ax.axvline(j - 0.5, color="white", lw=0.25)
a2 = cv.ax(46, 11 + 2.3 * len(rows) + 1, 70, 2.3); a2.imshow(np.array([[2] * B5["match"] + [0] * (B5["files"] - B5["match"])], float), aspect="auto", cmap=ListedColormap([C["dup"], "#9ECAE1", "#08519C"]), vmin=0, vmax=2, interpolation="nearest"); frameless(a2); a2.set_xticks([]); a2.set_yticks([0]); a2.set_yticklabels(["Tool, files fingerprinted anew · %d/%d" % (B5["match"], B5["files"])])
for j in range(1, B5["files"]): a2.axvline(j - 0.5, color="white", lw=0.2)
swatches(46, 11 + 2.3 * (len(rows) + 1) + 3, (("#08519C", "identical"), ("#9ECAE1", "data identical, header differs"), (C["dup"], "different"))); print("a", [(r[0], collections.Counter(r[1])) for r in rows], B5)
# ---------- b: scan-time conflicts
Gc = rd_("b4_gc_conflicts.tsv"); dt = (pd.to_datetime(Gc.sa, errors="coerce") - pd.to_datetime(Gc.sb, errors="coerce")).abs().dt.total_seconds() / 3600; Gc["lh"] = np.log10(dt.clip(lower=1 / 60)); CL = [("placeholder date (Jan 1, 00:00:00)", "placeholder date", "#BDBDBD"), ("whole-hour shift <=24 h (time zone)", "whole-hour shift", "#6BAED6"), ("<=1 d", "other, ≤1 day", "#FD8D3C"), (">1 d", "other, >1 day", C["dup"])]
cv.tag(122, 6, "b", "Scan-time conflicts"); ax = cv.ax(134, 11, 42, 17); bins = np.linspace(-2, 6, 33); bot = np.zeros(len(bins) - 1)
for k, lab, c_ in CL:
    h = np.histogram(Gc[Gc.cls == k].lh.dropna(), bins)[0]; ax.bar(bins[:-1], h, width=np.diff(bins), bottom=bot, align="edge", color=c_, lw=0); bot += h
ax.set_yscale("symlog", linthresh=10); ax.set_ylim(0, 1500); ax.set_yticks([0, 10, 100, 1000]); ax.set_yticklabels(["0", "10", "100", "1,000"]); ax.minorticks_off(); ax.set_xticks([-1.78, 0, np.log10(24), np.log10(8766)]); ax.set_xticklabels(["1 min", "1 h", "1 d", "1 y"]); ax.set_xlabel("Difference between time stamps"); ax.set_ylabel("Array pairs")
for q, (k, lab, c_) in enumerate(CL): cv.text(124 + (q % 2) * 27, 38 + (q // 2) * 2.9, "■", color=c_, fontsize=SM); cv.text(126.2 + (q % 2) * 27, 38 + (q // 2) * 2.9, "%s, %d" % (lab.replace("other, ", ""), (Gc.cls == k).sum()), fontsize=SM)
print("b", Gc.cls.value_counts().to_dict(), "unparsed", int(Gc.lh.isna().sum()))
# ---------- c: evaluable series
fc = FD + "s1c_share.tsv"
if not os.path.exists(fc):
    src = open(P + "scripts/gu67c_b4_cons.py").read(); cut = src.index("\nrows = []\nfor (a, b), v in tw.items():"); G = {"__name__": "gu67c"}; sys.argv = ["x", P.rstrip("/")]; exec(compile(src[:cut], "gu67c_head", "exec"), G); sys.argv = argv0
    pd.DataFrame([dict(gse=a, ncel=len(set(q[0] for q in G["fl"].get(a, {}).get("cel", []))), nfp=len(G["S"][a]), ev=a in G["ev"]) for a in G["ser"]]).to_csv(fc, sep="\t", index=False)
Sc = pd.read_csv(fc, sep="\t"); w = Sc[Sc.ncel > 0].copy(); w["sh"] = w.nfp / w.ncel; y2 = 49; cv.tag(2, y2, "c", "Arrays with a usable fingerprint, per series")
ax = cv.ax(14, y2 + 5, 38, 22); ax.hist(w.sh, bins=np.linspace(0, 1, 41), color="#4D4D4D", lw=0); ax.set_yscale("log"); ax.axvline(0.8, color="black", lw=0.3, ls=(0, (3, 2))); ax.set_xticks([0, .5, .8, 1]); ax.set_xticklabels(["0", "50", "80", "100"]); ax.set_xlabel("Arrays fingerprinted (%)"); ax.set_ylabel("Series"); ax.minorticks_off(); ax.set_yticks([1, 100, 10000]); ax.set_yticklabels(["1", "100", "10,000"])
ax.text(0.04, 0.95, "%s series listed\n%s with CEL files\n%s evaluable" % (format(len(Sc), ","), format(len(w), ","), format(int(Sc.ev.sum()), ",")), transform=ax.transAxes, va="top", fontsize=SM, linespacing=1.15); print("c", len(Sc), len(w), int(Sc.ev.sum()), "share==1: %.3f" % (w.sh == 1).mean())
# ---------- d: paper-side incidence under alternative definitions
Pp = pd.read_csv(R + "b4c_papers.tsv", sep="\t", dtype={"pmid": str}); A = rd_("b4c_pairs_annot.tsv"); A["key"] = A.g1 + "|" + A.g2; OV = dict(zip(A.key, A.ov)); NN = dict(zip(A.key, A.n)); Pp["pl"] = Pp.pairs.fillna("").map(lambda s: re.findall(r"GSE\d+\|GSE\d+", s)); pc = collections.Counter(k for s in Pp.pl for k in s); top5 = {k for k, _ in pc.most_common(5)}
U3 = json.load(open(R + "u3_summary.json"))["P1_all"]; B10 = json.load(open(R + "b10_summary.json")); N = len(Pp)
DEF = [("Any twin pair", int(Pp.N.sum()), N), ("≥2 shared arrays", int(Pp.pl.map(lambda s: any(NN[k] >= 2 for k in s)).sum()), N), ("≥10 shared arrays", int(Pp.pl.map(lambda s: any(NN[k] >= 10 for k in s)).sum()), N), ("Overlap ≥50%", int(Pp.pl.map(lambda s: any(OV[k] >= .5 for k in s)).sum()), N), ("Overlap ≥90%", int(Pp.pl.map(lambda s: any(OV[k] >= .9 for k in s)).sum()), N), ("Without the five most co-used pairs", int(Pp.pl.map(lambda s: any(k not in top5 for k in s)).sum()), N), ("Validation studies", int(Pp[Pp.val].N.sum()), int(Pp.val.sum())), ("Other studies", int(Pp[~Pp.val].N.sum()), int((~Pp.val).sum())), ("Other arrays, binary formats", B10["after_R2"]["papers"]["with_twin_pair"], B10["after_R2"]["papers"]["papers"]), ("Other arrays, all formats", B10["all_types"]["papers"]["with_twin_pair"], B10["all_types"]["papers"]["papers"]), ("RNA-seq", U3["N"], U3["D"])]
cv.tag(60, y2, "d", "Paper-side incidence under alternative definitions"); ax = cv.ax(113, y2 + 4.5, 40, 2.3 * len(DEF)); yy = np.arange(len(DEF)); cols = [C["val"]] * 8 + ["#1F77B4"] * 2 + ["#41AB5D"]
ax.barh(yy, [100 * k / n for _, k, n in DEF], color=cols, height=0.72, lw=0)
for i, (_, k, n) in enumerate(DEF): lo, hi = wilson(k, n); ax.plot([100 * lo, 100 * hi], [i, i], color="black", lw=0.6); ax.text(101 * hi + 1.2, i, "%s/%s" % (format(k, ","), format(n, ",")), va="center", fontsize=SM)
ax.set_ylim(len(DEF) - 0.5, -0.5); ax.set_yticks(yy); ax.set_yticklabels([d[0] for d in DEF]); ax.set_xlim(0, 32); ax.set_xticks([0, 10, 20, 30]); ax.set_xlabel("Papers with a twin pair (%)"); ax.tick_params(axis="y", length=0); print("d", [(d[0], d[1], d[2], "%.4f" % (d[1] / d[2])) for d in DEF])
# ---------- e: RNA-seq papers by year
U = pd.read_csv(R + "u3_papers.tsv", sep="\t"); y3 = y2 + 37; cv.tag(2, y3, "e", "Papers citing ≥2 RNA-seq series"); yr = np.arange(2014, 2027); tot = np.array([(U.year == y).sum() for y in yr]); af = np.array([((U.year == y) & U.N).sum() for y in yr])
ax = cv.ax(14, y3 + 5, 38, 22); ax.bar(yr, tot - af, bottom=af, color="#D0D0D0", width=0.8, lw=0); ax.bar(yr, af, color="#41AB5D", width=0.8, lw=0); ax.set_xticks([2015, 2020, 2025]); ax.set_ylabel("Papers"); comma(ax); ax.set_xlabel("Publication year"); ax.text(0.04, 0.95, "%d of %s\nwith a twin pair\n(%.2f%%)" % (U.N.sum(), format(len(U), ","), 100 * U.N.mean()), transform=ax.transAxes, va="top", fontsize=SM, linespacing=1.15); print("e", len(U), int(U.N.sum()), "%.4f" % U.N.mean())
# ---------- f: clinical labels of duplicate samples
L = []
for l in open(P + "logs/gu47.log"):
    m = re.match(r"(GSE\d+) (GSE\d+) (\w+) twins with labels (\d+) event agree ([\d.]+) time ratio ([\d.eE+-]+) spearman ([\d.-]+|NA|nan)", l)
    if m: L.append(dict(a=m.group(1), b=m.group(2), end=m.group(3), n=int(m.group(4)), ev=float(m.group(5)), ratio=float(m.group(6)), rho=float(m.group(7)) if m.group(7) not in ("NA", "nan") else np.nan))
Lb = pd.DataFrame(L).sort_values(["ev", "rho"], ascending=False).reset_index(drop=True); cv.tag(60, y3, "f", "Clinical labels of duplicate samples in the two series")
a0 = cv.ax(84, y3 + 5, 92, 6); a0.bar(np.arange(len(Lb)), Lb.n, color="#4D4D4D", width=0.8, lw=0); a0.set_xlim(-0.5, len(Lb) - 0.5); a0.set_xticks([]); a0.set_yscale("log"); a0.set_yticks([10, 100]); a0.set_yticklabels(["10", "100"]); a0.minorticks_off(); a0.set_ylabel("Duplicates\nwith labels", rotation=0, ha="right", va="center", labelpad=3, linespacing=1.0)
ax = cv.ax(84, y3 + 12, 92, 2.4); im1 = ax.imshow(Lb.ev.values[None, :], aspect="auto", cmap=SEQ_G, vmin=0, vmax=1, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks([0]); ax.set_yticklabels(["Event agreement"])
ax = cv.ax(84, y3 + 14.8, 92, 2.4); im2 = ax.imshow(Lb.rho.values[None, :], aspect="auto", cmap=bad(DIV, "#E3E3E3"), vmin=-1, vmax=1, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks([0]); ax.set_yticklabels(["Follow-up time, ρ"]); ax.set_xlabel("%d series pairs with survival labels on both sides" % len(Lb), labelpad=2)
cv.cbar(im1, 84, y3 + 23.5, 20, "Agreement (%)", [0, .5, 1], ticklabels=["0", "50", "100"]); cv.cbar(im2, 112, y3 + 23.5, 20, "Spearman ρ", [-1, 0, 1]); print("f pairs", len(Lb), "event agree median %.3f min %.3f" % (Lb.ev.median(), Lb.ev.min()), "rho median %.3f min %.3f" % (Lb.rho.median(), Lb.rho.min()), "n<0:", int((Lb.rho < 0).sum()), Lb[Lb.rho < 0.5][["a", "b", "n", "ev", "rho"]].to_dict("records"))
# ---------- g: performance reported in abstracts
C1 = pd.read_csv(R + "c1_papers.tsv", sep="\t", dtype={"pmid": str}); c1 = C1[C1.amax.notna()].copy(); c1["tier"] = np.where(~c1.N.astype(str).eq("True"), 0, np.where(c1.maxov < .5, 1, np.where(c1.maxov < .9, 2, 3))); y4 = y3 + 37; cv.tag(2, y4, "g", "AUC or C-index reported in abstracts")
TL = ["No twin pair", "Overlap <50%", "50–90%", "≥90%"]; ax = cv.ax(24, y4 + 5, 30, 24); grid = np.linspace(0.45, 1.02, 300); grp = [c1[c1.tier == t].amax.values for t in range(4)]; ridge(ax, grp[::-1], ["#D0D0D0", "#FDBB84", "#EF6548", "#B30000"][::-1], grid, height=1.3, bw=0.02, alpha=0.9, q=True)
ax.set_yticks(range(4)); ax.set_yticklabels(["%s · %s" % (t, format(len(g_), ",")) for t, g_ in zip(TL, grp)][::-1]); ax.set_ylim(-0.3, 4.6); ax.set_xlim(0.5, 1.01); ax.set_xticks([0.5, 0.75, 1]); ax.set_xlabel("Largest value in the abstract"); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); print("g n", len(c1), [(t, len(g_), "%.3f" % np.median(g_)) for t, g_ in zip(TL, grp)])
# ---------- h: matrix-value fingerprints on Affymetrix series
T0 = rd_("a1_twin_series_pairs.tsv"); Mx = rd_("b9_affy_matrix_pairs.tsv"); ms = set(map(frozenset, zip(Mx.g1, Mx.g2))); SAm = set()
for l_ in open(D + "b9_matfp_affy.jsonl"):
    x_ = json.loads(l_)
    if "blocks" in x_ and any(h for _, hs in x_["blocks"] for h in hs): SAm.add(x_["gse"])
T0 = T0[[(a in SAm) and (b in SAm) for a, b in zip(T0.g1, T0.g2)]].copy(); T0["rec"] = [frozenset(z) in ms for z in zip(T0.g1, T0.g2)]; T0["ob"] = np.minimum((T0.ov * 5).astype(int), 4); cv.tag(62, y4, "h", "Recovery by matrix-value fingerprints")
ax = cv.ax(73, y4 + 5, 33, 24); g_ = T0.groupby("ob").rec.agg(["sum", "size"]); ax.bar(g_.index, g_["size"] - g_["sum"], bottom=g_["sum"], color="#D0D0D0", width=0.8, lw=0); ax.bar(g_.index, g_["sum"], color="#08519C", width=0.8, lw=0); ax.set_xticks(range(5)); ax.set_xticklabels(["<20", "20–40", "40–60", "60–80", "≥80"], fontsize=SM); ax.set_xlabel("Overlap by CEL fingerprint (%)"); ax.set_ylabel("Series pairs"); ax.set_ylim(0, 1.2 * g_["size"].max())
ax.text(0.5, 0.96, "%d of %d recovered" % (T0.rec.sum(), len(T0)), transform=ax.transAxes, va="top", ha="center", fontsize=SM); print("h", int(T0.rec.sum()), len(T0), g_.to_dict())
# ---------- i: within-series identical fingerprints by file type, other arrays
R2 = B10["R2_by_type"]; ty = [k for k, v in sorted(R2.items(), key=lambda t: -t[1]["samples"]) if v["samples"] > 0]; cv.tag(110, y4, "i", "Identical fingerprints within a series, by file type")
ax = cv.ax(124, y4 + 5, 24, 2.4 * len(ty)); yy = np.arange(len(ty)); rt = [100 * R2[k]["rate"] for k in ty]; ax.barh(yy, rt, color=[C["dup"] if k in B10["R2_dropped_types"] else "#4D4D4D" for k in ty], height=0.72, lw=0); ax.set_xscale("symlog", linthresh=1); ax.set_xlim(0, 100); ax.set_xticks([0, 1, 10, 100]); ax.set_xticklabels(["0", "1", "10", "100"]); ax.minorticks_off(); ax.axvline(1, color="black", lw=0.3, ls=(0, (3, 2)))
ax.set_ylim(len(ty) - 0.5, -0.5); ax.set_yticks(yy); ax.set_yticklabels(ty); ax.tick_params(axis="y", length=0); ax.set_xlabel("Samples with a within-series copy (%)", x=0.9)
for i, k in enumerate(ty): ax.text(130, i, "%s/%s" % (format(R2[k]["with_within_series_copy"], ","), format(R2[k]["samples"], ",")), va="center", fontsize=SM, clip_on=False)
print("i", [(k, R2[k]["with_within_series_copy"], R2[k]["samples"]) for k in ty], "dropped", B10["R2_dropped_types"])
sys.argv = argv0; cv.save(final="final" in sys.argv)
