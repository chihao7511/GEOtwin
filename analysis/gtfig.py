# gtfig: shared figure style for the GEOtwin manuscript. Final physical size (180 mm wide), Arial, every panel = bold letter + one neutral identifier line.
import os, sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.ticker
import matplotlib.pyplot as plt
import matplotlib.font_manager as _fm
for _f in ("Arial.ttf", "Arial Bold.ttf", "Arial Italic.ttf", "Arial Bold Italic.ttf"): _fm.fontManager.addfont("/home/hchi/.local/share/fonts/" + _f)
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, LogNorm, Normalize, ListedColormap
from matplotlib.patches import Rectangle, Polygon, PathPatch
from matplotlib.path import Path
from matplotlib.collections import LineCollection, PolyCollection
P = "/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220/"; R = P + "results/"; D = P + "data/"; FD = R + "figdata/"; OUT = P + "figures/"
os.makedirs(OUT, exist_ok=True); os.makedirs(FD, exist_ok=True)
MM = 1 / 25.4; W = 180; BASE = 6.5; SM = 6.0
plt.rcParams.update({"font.family": "Arial", "font.size": BASE, "axes.labelsize": BASE, "axes.titlesize": BASE, "xtick.labelsize": SM, "ytick.labelsize": SM, "legend.fontsize": SM,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.default": "regular", "axes.unicode_minus": True,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2, "xtick.minor.size": 1.2, "xtick.minor.width": 0.35, "ytick.minor.size": 1.2, "ytick.minor.width": 0.35,
    "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "axes.labelpad": 1.5, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42, "lines.linewidth": 0.8,
    "legend.frameon": False, "legend.handletextpad": 0.3, "legend.borderaxespad": 0.2, "legend.labelspacing": 0.25, "legend.handlelength": 1.0, "legend.columnspacing": 0.8,
    "axes.edgecolor": "black", "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black", "figure.dpi": 300, "hatch.linewidth": 0.4})
# colours fixed across the manuscript (defined once in the legend of Fig. 1)
C = dict(asis="#D95F02", dd="#1F77B4", dup="#D62728", new="#8C8C8C", decl="#2CA02C", undecl="#4D4D4D", val="#7B3294", other="#BDBDBD", grey="#DDDDDD", diag="#1B9E77", prog="#E7298A")
DIV = LinearSegmentedColormap.from_list("div", ["#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"])
SEQ_O = LinearSegmentedColormap.from_list("seqo", ["#FFFFFF", "#FEE8C8", "#FDBB84", "#EF6548", "#B30000", "#5A0000"])
SEQ_B = LinearSegmentedColormap.from_list("seqb", ["#FFFFFF", "#DEEBF7", "#9ECAE1", "#4292C6", "#08519C", "#08306B"])
SEQ_P = LinearSegmentedColormap.from_list("seqp", ["#FFFFFF", "#EFEDF5", "#BCBDDC", "#807DBA", "#54278F", "#3F007D"])
SEQ_G = LinearSegmentedColormap.from_list("seqg", ["#FFFFFF", "#E5F5E0", "#A1D99B", "#41AB5D", "#006D2C", "#00441B"])
SEQ_K = LinearSegmentedColormap.from_list("seqk", ["#FFFFFF", "#E6E6E6", "#BDBDBD", "#737373", "#252525"])
def bad(cm, col="#E3E3E3"):
    cm = cm.copy(); cm.set_bad(col); return cm
class Canvas:
    """All coordinates in mm from the top-left corner of a 180 mm wide page."""
    def __init__(self, H, name): self.H = H; self.name = name; self.fig = plt.figure(figsize=(W * MM, H * MM))
    def ax(self, x, y, w, h, **kw): return self.fig.add_axes([x / W, 1 - (y + h) / self.H, w / W, h / self.H], **kw)
    def tag(self, x, y, letter, label=""):
        self.fig.text(x / W, 1 - y / self.H, letter, fontsize=8.5, fontweight="bold", va="baseline", ha="left")
        if label: self.fig.text((x + 3.4) / W, 1 - y / self.H, label, fontsize=BASE, va="baseline", ha="left")
    def text(self, x, y, s, **kw):
        kw.setdefault("fontsize", SM); kw.setdefault("va", "baseline"); kw.setdefault("ha", "left"); return self.fig.text(x / W, 1 - y / self.H, s, **kw)
    def cbar(self, im, x, y, w, label="", ticks=None, h=1.3, ticklabels=None, extend="neither"):
        lo_, hi_ = im.get_clim()
        if ticks is not None and extend == "neither" and max(ticks) > hi_: im.set_clim(lo_, max(ticks))
        kx = self.ax(x, y, w, h); kb = plt.colorbar(im, cax=kx, orientation="horizontal", extend=extend); kb.outline.set_linewidth(0.3)
        if ticks is not None: kb.set_ticks(ticks)
        if ticklabels is not None: kb.set_ticklabels(ticklabels)
        kx.tick_params(length=1.5, width=0.3, labelsize=SM, pad=1); kx.minorticks_off(); kx.set_xlabel(label, fontsize=SM, labelpad=1); return kx
    def vbar(self, im, x, y, h, label="", ticks=None, w=1.3, ticklabels=None):
        kx = self.ax(x, y, w, h); kb = plt.colorbar(im, cax=kx, orientation="vertical"); kb.outline.set_linewidth(0.3)
        if ticks is not None: kb.set_ticks(ticks)
        if ticklabels is not None: kb.set_ticklabels(ticklabels)
        kx.tick_params(length=1.5, width=0.3, labelsize=SM, pad=1); kx.minorticks_off(); kx.set_ylabel(label, fontsize=SM, labelpad=1.5); return kx
    def save(self, final=False):
        fig = self.fig; fig.canvas.draw(); r = fig.canvas.get_renderer(); fs = [t.get_fontsize() for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip() and t.get_visible()]
        bb = fig.get_tightbbox(r); w, h = fig.get_size_inches(); out = (bb.x0 < -0.01 or bb.y0 < -0.01 or bb.x1 > w + 0.01 or bb.y1 > h + 0.01)
        fig.savefig(OUT + self.name + ".pdf"); fig.savefig(OUT + self.name + ".png", dpi=200)
        if final:
            from PIL import Image
            fig.savefig(OUT + self.name + "_600.png", dpi=600); Image.open(OUT + self.name + "_600.png").convert("RGB").save(OUT + self.name + ".tiff", compression="tiff_lzw", dpi=(600, 600)); os.remove(OUT + self.name + "_600.png")
        print("saved %s  canvas %.1f x %.1f mm  min font %.1f pt  content outside canvas: %s  (tight bbox %.1f..%.1f x %.1f..%.1f mm)" % (self.name, w / MM, h / MM, min(fs), out, bb.x0 / MM, bb.x1 / MM, bb.y0 / MM, bb.y1 / MM))
def clean(ax, left=True, bottom=True):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.spines["left"].set_visible(left); ax.spines["bottom"].set_visible(bottom)
    if not left: ax.tick_params(left=False, labelleft=False)
    if not bottom: ax.tick_params(bottom=False, labelbottom=False)
def frameless(ax):
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(length=0)
def heat(ax, M, cmap, vmin=None, vmax=None, norm=None, aspect="auto", grid=False):
    A = np.ma.masked_invalid(np.asarray(M, float)); im = ax.imshow(A, aspect=aspect, cmap=bad(cmap), vmin=None if norm else vmin, vmax=None if norm else vmax, norm=norm, interpolation="nearest", rasterized=A.size > 4000)
    frameless(ax); return im
def pfmt(p, sym=True):
    """P value as rich text: italic P, a x 10^b for small values."""
    pre = r"$\mathit{P}$" if sym else ""
    if p < 0.001:
        m, e = ("%.1e" % p).split("e"); return pre + (" = " if sym else "") + "%s × 10$^{−%d}$" % (m, abs(int(e)))
    return pre + (" = " if sym else "") + ("%.3f" % p if p < 0.1 else "%.2f" % p)
def swarm_x(y, width=0.36, nb=28):
    y = np.asarray(y, float); x = np.zeros(len(y)); ok = np.isfinite(y)
    if ok.sum() < 2: return x
    lo, hi = np.nanmin(y), np.nanmax(y); b = np.floor((y - lo) / ((hi - lo + 1e-12) / nb)).astype(int); mx = max(np.bincount(b[ok]).max(), 1)
    for k in np.unique(b[ok]):
        ix = np.where(ok & (b == k))[0]; n = len(ix); off = (np.arange(n) - (n - 1) / 2) / max(mx - 1, 1) * 2 * width if n > 1 else np.zeros(1); x[ix[np.argsort(y[ix])]] = off[np.argsort(np.abs(off))]
    return x
def kde(v, grid, bw=None):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) < 2: return np.zeros_like(grid)
    s = bw or max(1.06 * min(v.std(ddof=1), (np.percentile(v, 75) - np.percentile(v, 25)) / 1.34 or v.std(ddof=1)) * len(v) ** -0.2, 1e-3)
    return np.exp(-0.5 * ((grid[:, None] - v[None, :]) / s) ** 2).sum(1) / (len(v) * s * np.sqrt(2 * np.pi))
def ridge(ax, groups, colors, grid, height=0.9, bw=None, lw=0.5, alpha=0.75, rug=None, q=True, base=None):
    """One density ridge per group, stacked upwards; optional rug of raw values and quartile ticks."""
    for i, (v, c) in enumerate(zip(groups, colors)):
        v = np.asarray(v, float); v = v[np.isfinite(v)]; y0 = i if base is None else base[i]
        if len(v) < 2: continue
        d = kde(v, grid, bw); d = d / d.max() * height
        ax.fill_between(grid, y0, y0 + d, color=c, alpha=alpha, lw=0, zorder=2 * (len(groups) - i)); ax.plot(grid, y0 + d, color="black", lw=lw * 0.6, zorder=2 * (len(groups) - i) + 1)
        if q:
            for qq, l in ((25, 0.4), (50, 0.9), (75, 0.4)):
                x = np.percentile(v, qq); ax.plot([x, x], [y0, y0 + np.interp(x, grid, d)], color="black", lw=l, zorder=2 * (len(groups) - i) + 1)
        if rug is not None: ax.plot(v, np.full(len(v), y0 - rug), "|", color=c, ms=2.2, mew=0.3, alpha=0.6, zorder=1)
def comma(ax, axis="y"):
    f = matplotlib.ticker.FuncFormatter(lambda v, _: format(int(round(v)), ","))
    (ax.yaxis if axis == "y" else ax.xaxis).set_major_formatter(f)
def halfviolin(ax, v, pos, color, grid, side=1, width=0.4, bw=None, alpha=0.6, vert=True):
    d = kde(v, grid, bw)
    if d.max() <= 0: return
    d = d / d.max() * width
    if vert: ax.fill_betweenx(grid, pos, pos + side * d, color=color, alpha=alpha, lw=0); ax.plot(pos + side * d, grid, color="black", lw=0.3)
    else: ax.fill_between(grid, pos, pos + side * d, color=color, alpha=alpha, lw=0); ax.plot(grid, pos + side * d, color="black", lw=0.3)
def box(ax, v, pos, width=0.12, color="black", vert=True, lw=0.6):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) == 0: return
    q1, m, q3 = np.percentile(v, [25, 50, 75])
    if vert: ax.add_patch(Rectangle((pos - width / 2, q1), width, q3 - q1, fc="white", ec=color, lw=lw, zorder=4)); ax.plot([pos - width / 2, pos + width / 2], [m, m], color=color, lw=lw * 1.6, zorder=5)
    else: ax.add_patch(Rectangle((q1, pos - width / 2), q3 - q1, width, fc="white", ec=color, lw=lw, zorder=4)); ax.plot([m, m], [pos - width / 2, pos + width / 2], color=color, lw=lw * 1.6, zorder=5)
def boot_ci(v, f=np.mean, n=5000, seed=20261230):
    v = np.asarray(v, float); v = v[np.isfinite(v)]; rng = np.random.default_rng(seed); b = np.array([f(v[rng.integers(0, len(v), len(v))]) for _ in range(n)]); return np.percentile(b, [2.5, 97.5])
def rdmat(f):
    """Read one processed matrix (probes x samples) stored by the analysis scripts."""
    b = D + "mat/" + f; p = open(b + ".probe").read().split("\n"); g = open(b + ".gsm").read().split("\n"); p = [x for x in p if x]; g = [x for x in g if x]
    return pd.DataFrame(np.fromfile(b + ".bin", dtype="<f4").reshape(len(g), len(p)).T, index=p, columns=g)
