# Fig. 2: incidence and use in the literature
import sys; sys.path.insert(0, "/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220/scripts")
from gtfig import *
import json, re, sqlite3, collections
cv = Canvas(236, "Fig2"); fig = cv.fig
def swatches(x, y, items):
    for c_, t_ in items:
        fig.patches.append(Rectangle((x / W, 1 - (y + 0.2) / cv.H), 1.8 / W, 1.8 / cv.H, fc=c_, lw=0, transform=fig.transFigure)); cv.text(x + 2.6, y, t_, fontsize=SM); x += 5.5 + len(t_) * 0.98
EP = {}
for l in open(D + "epmc_geo_all.jsonl"):
    x = json.loads(l)
    if x.get("pmid"): EP[str(x["pmid"])] = (int(x.get("pubYear") or 0), x.get("journalTitle") or "")
Pp = pd.read_csv(R + "b4c_papers.tsv", sep="\t", dtype={"pmid": str}); Pp["year"] = Pp.pmid.map(lambda p: EP.get(p, (0, ""))[0]); Pp["jr"] = Pp.pmid.map(lambda p: EP.get(p, (0, ""))[1]); Pp["pl"] = Pp.pairs.fillna("").map(lambda s: re.findall(r"GSE\d+\|GSE\d+", s))
A = pd.read_csv(R + "b4c_pairs_annot.tsv", sep="\t"); A["key"] = A.g1 + "|" + A.g2; OV = dict(zip(A.key, A.ov)); DIS = dict(zip(A.key, A.disease)); Pp["mx"] = Pp.pl.map(lambda s: max([OV.get(k, np.nan) for k in s], default=np.nan))
Bq = pd.read_csv(R + "b10_papers_all.tsv", sep="\t", dtype={"pmid": str}); Bq["year"] = Bq.pmid.map(lambda p: EP.get(p, (0, ""))[0]); Bq["pl"] = Bq.pairs.fillna("").map(lambda s: re.findall(r"GSE\d+\|GSE\d+", s)); Bq["N"] = Bq.pl.map(len) > 0 if Bq.N.dtype != bool else Bq.N
print("papers", len(Pp), "affected", int(Pp.N.sum()), "val", int(Pp.val.sum()), "year missing", int((Pp.year == 0).sum()), "| non-Affy", len(Bq), int(Bq.N.sum()), "max ov missing among affected", int(Pp[Pp.N].mx.isna().sum()))
BQL = "Other arrays, validation"
Y0, Y1 = 2008, 2026; YR = np.arange(Y0, Y1 + 1)
# ---------- a: papers by year
cv.tag(2, 6, "a", "Papers citing ≥2 third-party array series")
for j, (lab, d, c_) in enumerate((("Affymetrix, validation", Pp[Pp.val], C["val"]), ("Affymetrix, other", Pp[~Pp.val], "#4D4D4D"), (BQL, Bq, "#1F77B4"))):
    x = 17 + j * 28; tot = np.array([(d.year == y).sum() for y in YR]); aff = np.array([((d.year == y) & d.N).sum() for y in YR]); rate = np.where(tot >= 30, aff / np.maximum(tot, 1), np.nan)
    a0 = cv.ax(x, 15, 21, 8); a0.plot(YR, 100 * rate, color=c_, lw=0.9, marker="o", ms=1.6, mew=0); a0.set_ylim(0, 40); a0.set_yticks([0, 20, 40]); a0.set_xlim(Y0 - 0.7, Y1 + 0.7); a0.set_xticks([]); a0.spines["bottom"].set_visible(False)
    if j == 0: a0.set_ylabel("With twin\npair (%)", rotation=0, ha="right", va="center", labelpad=3, linespacing=1.0)
    else: a0.set_yticklabels([])
    a0.text(0.0, 1.12, "%s\n%.1f%% (%s of %s)" % (lab, 100 * d.N.mean(), format(int(d.N.sum()), ","), format(len(d), ",")), transform=a0.transAxes, fontsize=SM, va="bottom", linespacing=1.1)
    ax = cv.ax(x, 25, 21, 17); ax.bar(YR, tot - aff, bottom=aff, color="#D0D0D0", width=0.8, lw=0); ax.bar(YR, aff, color=c_, width=0.8, lw=0); ax.set_xlim(Y0 - 0.7, Y1 + 0.7); ax.set_xticks([2010, 2018, 2026]); ax.set_xlabel("Publication year" if j == 1 else "")
    if j == 0: ax.set_ylabel("Papers")
    comma(ax)
    print("a", lab, len(d), int(d.N.sum()), "%.4f" % d.N.mean(), "rate 2020-26", np.round(rate[-7:], 3).tolist())
# ---------- b: largest overlap per affected paper, by year
Af = Pp[Pp.N & Pp.mx.notna()]; cv.tag(97, 6, "b", "Largest overlap per paper"); yrs = [y for y in range(2011, 2027) if (Af.year == y).sum() >= 25]
ax = cv.ax(106, 11, 21, 31); grid = np.linspace(0, 1, 200); ridge(ax, [Af[Af.year == y].mx.values for y in yrs][::-1], ["#B39DDB"] * len(yrs), grid, height=1.7, bw=0.045, alpha=0.85, q=True)
ax.set_yticks(range(len(yrs))); ax.set_yticklabels([str(y) if y % 2 == 0 else "" for y in yrs][::-1]); ax.set_ylim(-0.3, len(yrs) + 1.3); ax.set_xlim(0, 1); ax.set_xticks([0, .5, 1]); ax.set_xticklabels(["0", "50", "100"]); ax.set_xlabel("Overlap (%)"); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
q = np.percentile(Af.mx, [25, 50, 75]); print("b n", len(Af), "median %.3f IQR %.3f-%.3f" % (q[1], q[0], q[2]), "years", yrs[0], yrs[-1])
# ---------- c: incidence by number of series cited
cv.tag(132, 6, "c", "Incidence by number of series cited"); Pp["nb"] = Pp.n.clip(upper=10); g = Pp.groupby("nb").N.agg(["sum", "size"]); ax = cv.ax(142, 11, 35, 31); x0 = 0; tot = len(Pp)
for nb, r in g.iterrows():
    w = r["size"] / tot; f = r["sum"] / r["size"]; ax.add_patch(Rectangle((x0, 0), w, f, fc=C["val"], lw=0)); ax.add_patch(Rectangle((x0, f), w, 1 - f, fc="#D9D9D9", lw=0)); ax.plot([x0 + w, x0 + w], [0, 1], color="white", lw=0.5)
    if w > 0.07: ax.text(x0 + w / 2, min(f + 0.03, 0.9), "%.0f%%" % (100 * f), ha="center", va="bottom", fontsize=SM)
    if w > 0.045 or nb == 10: ax.text(x0 + w / 2, -0.035, "≥10" if nb == 10 else "%d" % nb, ha="center", va="top", fontsize=SM)
    x0 += w
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([]); ax.set_yticks([0, .5, 1]); ax.set_yticklabels(["0", "50", "100"]); ax.set_ylabel("Papers with a twin pair (%)"); ax.set_xlabel("Series cited (width = papers)", labelpad=10.5); ax.spines["bottom"].set_visible(False)
print("c", {int(k): "%d/%d=%.3f" % (r["sum"], r["size"], r["sum"] / r["size"]) for k, r in g.iterrows()})
# ---------- d: disease area by year
Af = Pp[Pp.N].copy(); Af["ds"] = Af.pl.map(lambda s: sorted({DIS[z] for z in s if z in DIS})); cnt = collections.Counter(x for s in Af.ds for x in s); dl = [k for k, _ in cnt.most_common() if k != "unclassified"] + ["unclassified"]
SH = {"COPD/asthma/airway": "Airway disease", "leukaemia/lymphoma/myeloma": "Leukaemia, lymphoma, myeloma", "diabetes/kidney/transplant": "Diabetes, kidney, transplant", "rheumatic/autoimmune": "Rheumatic, autoimmune", "prostate/bladder/kidney cancer": "Urological cancer", "liver disease (non-cancer)": "Liver disease", "neuro/psychiatric": "Neurological, psychiatric", "gastric/oesophageal cancer": "Gastro-oesophageal cancer", "cardiovascular/PAH": "Cardiovascular", "unclassified": "Unclassified"}
Hd = np.zeros((len(dl), len(YR)))
for s, y in zip(Af.ds, Af.year):
    if Y0 <= y <= Y1:
        for x in s: Hd[dl.index(x), y - Y0] += 1
cv.tag(2, 51, "d", "Disease area by year"); Hm = Hd.copy(); Hm[Hm == 0] = np.nan; rh = 2.1
ax = cv.ax(38, 55, 40, rh * len(dl)); im = ax.imshow(Hm, aspect="auto", cmap=bad(SEQ_P, "#FFFFFF"), norm=LogNorm(1, np.nanmax(Hm)), interpolation="nearest"); frameless(ax); ax.set_yticks(range(len(dl))); ax.set_yticklabels([SH.get(k, k[0].upper() + k[1:]) for k in dl]); ax.set_xticks([2, 8, 14]); ax.set_xticklabels(["2010", "2016", "2022"]); ax.tick_params(axis="x", length=2)
a1 = cv.ax(79.5, 55, 11, rh * len(dl)); a1.barh(range(len(dl)), [cnt[k] for k in dl], color="#54278F", height=0.8, lw=0); a1.set_ylim(len(dl) - 0.5, -0.5); a1.set_yticks([]); a1.set_xticks([0, 800]); a1.set_xlabel("Papers"); a1.spines["left"].set_visible(False)
cv.cbar(im, 38, 55 + rh * len(dl) + 6.5, 22, "Affected papers", [1, 10, 100], ticklabels=["1", "10", "100"]); nc = sum(1 for s in Af.ds if s and not any(("cancer" in x or "leukaemia" in x or x in ("glioma", "sarcoma")) for x in s)); print("d diseases", len(dl), "top", cnt.most_common(5), "papers with non-cancer only %.3f" % (nc / len(Af)))
yd = 55 + rh * len(dl)
# ---------- e: journals (treemap)
def squarify(sizes, x, y, w, h):
    sizes = list(sizes); out = []; tot = float(sum(sizes)); sizes = [s * w * h / tot for s in sizes]
    def worst(row, side): s = sum(row); return max(max(row) * side ** 2 / s ** 2, s ** 2 / (side ** 2 * min(row)))
    while sizes:
        side = min(w, h); row = [sizes.pop(0)]
        while sizes and worst(row + [sizes[0]], side) <= worst(row, side): row.append(sizes.pop(0))
        s = sum(row)
        if w >= h:
            rw = s / h; yy = y
            for r in row: out.append((x, yy, rw, r / rw)); yy += r / rw
            x += rw; w -= rw
        else:
            rh_ = s / w; xx = x
            for r in row: out.append((xx, y, r / rh_, rh_)); xx += r / rh_
            y += rh_; h -= rh_
    return out
J = Pp[Pp.jr != ""].groupby("jr").N.agg(["sum", "size"]); big = J[J["size"] >= 5].sort_values("size", ascending=False); small = J[J["size"] < 5]
cv.tag(98, 51, "e", "Journals"); ax = cv.ax(100, 55, 77, yd - 55); rects = squarify(list(big["size"]) + [small["size"].sum()], 0, 0, 77, yd - 55); shares = list(big["sum"] / big["size"]) + [small["sum"].sum() / small["size"].sum()]; names = list(big.index) + ["<5 papers each"]; nP = Normalize(0, 0.45); ax.set_xlim(0, 77); ax.set_ylim(yd - 55, 0); rd_ = fig.canvas.get_renderer(); nlab = 0
for (x, y, w, h), s, nm in zip(rects, shares, names):
    ax.add_patch(Rectangle((x, y), w, h, fc=SEQ_O(nP(s)), ec="white", lw=0.3))
    if w > 6 and h > 3:
        nm = re.sub(r" \(.*\)$", "", nm)
        for t in (nm, nm.replace(" ", "\n")):
            tx = ax.text(x + 0.6, y + 0.6, t, fontsize=SM, va="top", ha="left", linespacing=1.0, color="white" if nP(s) > 0.55 else "black"); bb = tx.get_window_extent(rd_).transformed(ax.transData.inverted())
            if abs(bb.width) <= w - 1.0 and abs(bb.height) <= h - 0.9: nlab += 1; break
            tx.remove()
print("e labelled", nlab); frameless(ax); ax.set_xticks([]); ax.set_yticks([]); sm = plt.cm.ScalarMappable(norm=nP, cmap=SEQ_O); cv.cbar(sm, 100, yd + 6.5, 22, "Papers with a twin pair (%)", [0, .15, .3, .45], ticklabels=["0", "15", "30", "45"], extend="max")
cv.text(128, yd + 8.3, "%s journals; area = papers citing ≥2 series" % format(len(J), ","), fontsize=SM); print("e journals", len(J), ">=5", len(big), ">=50", int((J["size"] >= 50).sum()), "affected in", int((J["sum"] > 0).sum()), "top", list(big.index[:6]))
# ---------- f: most co-used pairs by year
pc = collections.Counter(k for s in Pp.pl for k in s); top = [k for k, _ in pc.most_common(24)]; pcb = collections.Counter(k for s in Bq.pl for k in s); topb = [k for k, _ in pcb.most_common(6)]
Dc = pd.read_csv(R + "b4_declared.tsv", sep="\t"); DEC = dict(zip(Dc.g1 + "|" + Dc.g2, Dc.declared)); Db = pd.read_csv(R + "b10_declared.tsv", sep="\t"); DECb = dict(zip(Db.g1 + "|" + Db.g2, Db.declared)); OVb = dict(zip(Db.g1 + "|" + Db.g2, Db.ov))
def mat(top, d):
    Hh = np.zeros((len(top), len(YR)))
    for s, y in zip(d.pl, d.year):
        if Y0 <= y <= Y1:
            for k in s:
                if k in top: Hh[top.index(k), y - Y0] += 1
    return Hh
y3 = yd + 17.5; cv.tag(2, y3, "f", "Most co-used pairs by year"); rh = 2.1; nrm = LogNorm(1, 60)
for blk, (tp, d, ovd, decd, cnts, y_) in enumerate(((top, Pp, OV, DEC, pc, y3 + 5), (topb, Bq, OVb, DECb, pcb, y3 + 5 + rh * 24 + 1.5))):
    Hh = mat(tp, d); Hh[Hh == 0] = np.nan; h_ = rh * len(tp)
    ax = cv.ax(35, y_, 3.6, h_); ax.imshow(np.array([[ovd.get(k, np.nan), np.nan] for k in tp]), aspect="auto", cmap=bad(SEQ_K, "#FFFFFF"), vmin=0, vmax=1, interpolation="nearest"); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(len(tp))); ax.set_yticklabels([k.replace("|", " | ") for k in tp])
    for i, k in enumerate(tp): ax.add_patch(Rectangle((0.5, i - 0.5), 1, 1, fc=C["decl"] if decd.get(k) else "#4D4D4D", lw=0)); ax.axhline(i - 0.5, color="white", lw=0.3)
    ax = cv.ax(39.6, y_, 38, h_); im = ax.imshow(Hh, aspect="auto", cmap=bad(SEQ_O, "#FFFFFF"), norm=nrm, interpolation="nearest"); frameless(ax); ax.set_yticks([]); ax.set_xticks([2, 8, 14] if blk else []); ax.set_xticklabels(["2010", "2016", "2022"] if blk else []); ax.tick_params(axis="x", length=2 if blk else 0)
    a1 = cv.ax(79, y_, 11, h_); a1.barh(range(len(tp)), [cnts[k] for k in tp], color="#B30000" if blk == 0 else "#1F77B4", height=0.8, lw=0); a1.set_ylim(len(tp) - 0.5, -0.5); a1.set_yticks([]); a1.set_xlim(0, 320); a1.spines["left"].set_visible(False)
    if blk: a1.set_xticks([0, 300]); a1.set_xlabel("Papers")
    else: a1.set_xticks([]); a1.spines["bottom"].set_visible(False)
yf = y3 + 5 + rh * 30 + 1.5; cv.cbar(im, 50, yf + 7, 22, "Papers per year", [1, 10, 60], ticklabels=["1", "10", "60"]); cv.cbar(plt.cm.ScalarMappable(norm=Normalize(0, 100), cmap=SEQ_K), 14, yf + 7, 18, "Overlap (%)", [0, 50, 100]); swatches(50, y3, ((C["decl"], "declared"), ("#4D4D4D", "not declared")))
aff = Pp[Pp.N]; cov = lambda k: np.mean([any(z in set(top_all[:k]) for z in s) for s in aff.pl]); top_all = [k for k, _ in pc.most_common()]; known = {k for s in aff[aff.year <= 2023].pl for k in s}; late = aff[aff.year >= 2025]
print("f pairs co-used", len(pc), "top1", pc.most_common(1), "non-affy top1", pcb.most_common(1), "coverage top5 %.3f top20 %.3f top100 %.3f" % (cov(5), cov(20), cov(100)), "| pairs known by 2023:", len(known), "cover 2025-26 papers %.3f (n=%d)" % (np.mean([any(z in known for z in s) for s in late.pl]), len(late)))
# ---------- g: arrays counted more than once
C5 = pd.read_csv(R + "c5_papers.tsv", sep="\t"); cv.tag(98, y3, "g", "Arrays counted more than once, per paper")
ax = cv.ax(110, y3 + 5, 26, 26); hb = ax.hexbin(C5.nominal, C5.unique_array, gridsize=42, bins="log", xscale="log", yscale="log", cmap=SEQ_B, mincnt=1, linewidths=0, rasterized=True); lim = [8, C5.nominal.max() * 1.3]; ax.plot(lim, lim, color="black", lw=0.3, ls=(0, (3, 2))); ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
ax.set_xlabel("Arrays summed over cited series"); ax.set_ylabel("Distinct arrays"); ax.minorticks_off(); a1 = cv.ax(150, y3 + 5, 27, 26); hd = C5[C5.N].hidden; a1.hist(100 * hd, bins=np.arange(0, 72, 2.5), color=C["dup"], lw=0); a1.set_xlabel("Re-accessioned copies\n(% of accessions)", linespacing=1.05); a1.set_ylabel("Affected papers"); a1.set_xlim(0, 70)
qq = np.percentile(hd, [25, 50, 75]); a1.text(0.97, 0.96, "Median %.1f%%\n≥25%% in %.0f%%\nof papers" % (100 * qq[1], 100 * (hd >= .25).mean()), transform=a1.transAxes, ha="right", va="top", fontsize=SM, linespacing=1.15)
print("g papers", len(C5), "affected", int(C5.N.sum()), "hidden quartiles", np.round(qq, 3).tolist(), ">=25%% %.3f" % (hd >= .25).mean(), "median nominal %d unique %d" % (C5[C5.N].nominal.median(), C5[C5.N].unique_array.median()))
# ---------- h: full-text reading of 60 papers
M1 = pd.read_csv(R + "a2_manual60.tsv", sep="\t"); M2 = pd.read_csv(R + "a2_rater2.tsv", sep="\t"); M = M1.merge(M2[["n", "cls"]].rename(columns={"cls": "cls2"}), on="n"); M["use"] = M.use.fillna("none"); M = M.sort_values(["cls", "use", "max_ov"], ascending=[True, True, False]).reset_index(drop=True)
y4 = y3 + 44; cv.tag(98, y4, "h", "Full-text reading of 60 papers"); CC = {1: C["dup"], 2: C["decl"], 3: "#D0D0D0"}; UC = {"train_to_validation": C["val"], "parallel_cohorts": "#17BECF", "merged_or_pooled": "#8C564B", "none": "#FFFFFF"}
ax = cv.ax(122, y4 + 4.5, 55, 6.6)
for i, r in M.iterrows():
    ax.add_patch(Rectangle((i, 0), 1, 1, fc=CC[r.cls], ec="white", lw=0.3)); ax.add_patch(Rectangle((i, 1), 1, 1, fc=CC[r.cls2], ec="white", lw=0.3)); ax.add_patch(Rectangle((i, 2), 1, 1, fc=UC[r.use], ec="white", lw=0.3))
ax.set_xlim(0, 60); ax.set_ylim(3, 0); frameless(ax); ax.set_xticks([]); ax.set_yticks([0.5, 1.5, 2.5]); ax.set_yticklabels(["First pass", "Second pass", "Use of the pair"])
at = cv.ax(122, y4 + 12.3, 55, 4); at.bar(np.arange(60) + 0.5, M.max_ov, width=0.85, color="#4D4D4D", lw=0); at.set_xlim(0, 60); at.set_ylim(0, 1); at.set_xticks([]); at.set_yticks([0, 1]); at.set_yticklabels(["0", "100"]); at.set_ylabel("Overlap (%)", rotation=0, ha="right", va="center", labelpad=3); at.spines["bottom"].set_visible(False)
at = cv.ax(122, y4 + 17.6, 55, 4); at.scatter(np.arange(60) + 0.5, M.year, s=2.2, c="#4D4D4D", linewidths=0); at.set_xlim(0, 60); at.set_ylim(2008.5, 2027.5); at.set_xticks([]); at.set_yticks([2010, 2026]); at.set_ylabel("Year", rotation=0, ha="right", va="center", labelpad=3); at.spines["bottom"].set_visible(False)
swatches(100, y4 + 24, ((C["dup"], "treated as independent"), (C["decl"], "overlap handled"), ("#D0D0D0", "not analysed together"))); swatches(100, y4 + 27, ((C["val"], "training to validation"), ("#17BECF", "parallel cohorts"), ("#8C564B", "pooled")))
print("h n", len(M), "cls1", M.cls.value_counts().to_dict(), "cls2", M.cls2.value_counts().to_dict(), "agree %.3f" % (M.cls == M.cls2).mean(), "use", M.use.value_counts().to_dict(), "years", M.year.min(), M.year.max())
# ---------- i: array membership in four example papers
EX = {}
for l in open(R + "c4_extract.jsonl"): x = json.loads(l); EX[str(x["pmid"])] = x
Dp = pd.read_csv(R + "c4_paper_d_annot.tsv", sep="\t", dtype={"pmid": str}); Sm = pd.read_csv(R + "c4_series_metrics.tsv", sep="\t", dtype={"pmid": str}); con = sqlite3.connect(P + "tool/geotwin.sqlite")
def members(s): return dict(con.execute("select sg.gsm, fp.h from sg join fp on fp.gsm = sg.gsm where sg.gse = ? and fp.kind = 'affy'", (s,)).fetchall())
cand = []
for r in Dp[(Dp.conf == "high") & (Dp.same_gsm == 0)].sort_values("frac", ascending=False).itertuples():
    x = EX[r.pmid]; trn = [s for s in x["training_series"] if s.startswith("GSE")]; val = sorted(set(Sm[(Sm.pmid == r.pmid)].series)); val = [s for s in val if s not in trn]
    if 1 <= len(trn) <= 2 and 2 <= len(val) <= 3: cand.append((r.pmid, trn, val, r.task))
pick = []; seen = set()
for pm, trn, val, task in cand:
    k = frozenset(trn + val)
    if any(len(k & s) > 0 for s in seen): continue
    pick.append((pm, trn, val, task)); seen.add(k)
    if len(pick) == 4: break
yi = yf + 18; cv.tag(2, yi, "i", "Array membership in four example papers"); xi = 17
for pm, trn, val, task in pick:
    mem = {s: members(s) for s in trn + val}; th = {h for s in trn for h in mem[s].values()}; allh = []
    for s in trn + val:
        for h in mem[s].values():
            if h not in allh: allh.append(h)
    idx = {h: i for i, h in enumerate(allh)}; cat = np.zeros((len(trn) + len(val), len(allh)))
    for i, s in enumerate(trn + val):
        for h in mem[s].values(): cat[i, idx[h]] = 1 if s in trn else (3 if h in th else 2)
    w = 28.5; ax = cv.ax(xi, yi + 8, w, 2.1 * len(cat)); ax.imshow(cat, aspect="auto", cmap=ListedColormap(["#FFFFFF", "#4D4D4D", C["val"], C["dup"]]), vmin=0, vmax=3, interpolation="nearest", rasterized=True); frameless(ax); ax.set_xticks([]); ax.set_yticks(range(len(cat))); ax.set_yticklabels(trn + val)
    for i in range(1, len(cat)): ax.axhline(i - 0.5, color="white", lw=0.5)
    nv = sum(len(mem[s]) for s in val); nd = sum(1 for s in val for h in mem[s].values() if h in th); cv.text(xi - 14.5, yi + 4.8, "PMID %s · copies %d of %d" % (pm, nd, nv), fontsize=SM); print("i", pm, task, "train", trn, "val", val, "arrays", len(allh), "val copies %d/%d" % (nd, nv)); xi += 43.8
swatches(62, yi, (("#4D4D4D", "training"), (C["val"], "validation, new"), (C["dup"], "validation, copy of a training array")))
cv.save(final="final" in sys.argv)
