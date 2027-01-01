#!/usr/bin/env python
"""gu74: descriptive numbers for the figure plan (report only): archive-wide pair annotation (disease, shared contributor), paper-side by year / disease / journal / number of series, concentration, example cluster and example paper."""
import sys, json, re, collections, itertools, pandas as pd, numpy as np
P = sys.argv[1]; src = open(f"{P}/scripts/gu50_disease.py").read(); K = eval(re.search(r"^K=(\[.*?\])\ndef dis", src, re.M | re.S).group(1))
tt = {}; tx = {}; ct = collections.defaultdict(set)
for fn in ("hdr.jsonl", "hdr_b4.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        h = json.loads(l); g = h["gse"]; tt[g] = " ".join(h["ser"].get("title", [])); tx[g] = " ".join(" ".join(h["ser"].get(k, [])) for k in ("title", "summary", "overall_design"))
        for k in ("contributor", "contact_institute"):
            for v in h["ser"].get(k, []): ct[g].add(re.sub(r"\W+", " ", v).strip().lower())
def dis(g):
    for s in (tt.get(g, ""), tx.get(g, "")):
        for n, r in K:
            if re.search(r, s, re.I): return n
    return "unclassified"
T = pd.read_csv(f"{P}/results/b4c_twin_series_pairs.tsv", sep="\t"); T["disease"] = [dis(a) if dis(a) != "unclassified" else dis(b) for a, b in zip(T.g1, T.g2)]; T["share_contributor"] = [bool(ct[a] & ct[b]) for a, b in zip(T.g1, T.g2)]
D = pd.read_csv(f"{P}/results/b4c_papers.tsv", sep="\t", dtype={"pmid": str}); meta = {}
for l in open(f"{P}/data/epmc_geo_all.jsonl"):
    x = json.loads(l); meta[str(x.get("pmid") or x["id"])] = (x.get("pubYear"), x.get("journalTitle"))
D["year"] = pd.to_numeric(D.pmid.map(lambda p: meta.get(p, (None, None))[0]), errors="coerce"); D["journal"] = D.pmid.map(lambda p: meta.get(p, (None, None))[1])
N = D[D.N].copy(); N["pl"] = N.pairs.str.split(";"); cnt = collections.Counter(z for s in N.pl for z in s); T["papers"] = [cnt.get(f"{a}|{b}", 0) for a, b in zip(T.g1, T.g2)]; T.to_csv(f"{P}/results/b4c_pairs_annot.tsv", sep="\t", index=False)
print("pairs", len(T), "disease:", T.disease.value_counts().to_dict()); print("share contributor/institute", round(T.share_contributor.mean(), 4), "| among co-used", round(T[T.papers > 0].share_contributor.mean(), 4))
d = dict(zip(T.g1 + "|" + T.g2, T.disease)); N["ds"] = N.pl.map(lambda s: sorted({d[z] for z in s if z in d})); c = collections.Counter(x for s in N.ds for x in s); print("papers by disease:", c.most_common()); print("non-cancer share", round(N.ds.map(lambda s: any(not re.search("cancer|leuk|gliom|sarcom|unclass", x) for x in s)).mean(), 3))
print("year known", int(D.year.notna().sum()), "of", len(D)); y = D[D.year.between(2005, 2026)].groupby("year").agg(D=("N", "size"), N=("N", "sum")); y["rate"] = (y.N / y.D).round(3); print(y.T.to_string())
yv = D[D.val & D.year.between(2015, 2026)].groupby("year").N.agg(["size", "sum"]); print("validation by year", {int(k): [int(v["sum"]), int(v["size"])] for k, v in yv.iterrows()})
print("journals: all", D.journal.nunique(), "affected", N.journal.nunique(), "journals with >=50 papers", int((D.journal.value_counts() >= 50).sum()))
D["nb"] = D.n.clip(upper=10); print("rate by number of series:", {int(k): [int(v.sum()), len(v), round(v.mean(), 3)] for k, v in D.groupby("nb").N})
u = N.explode("pl"); vc = u.pl.value_counts(); print("co-used pairs", len(vc), "top k coverage", {k: round(u[u.pl.isin(vc.index[:k])].pmid.nunique() / len(N), 3) for k in (5, 20, 100, 300)}); print("top 12", vc.head(12).to_dict())
print("max overlap per affected paper quantiles:", np.round(N.pl.map(lambda s: max(dict(zip(T.g1 + "|" + T.g2, T.ov)).get(z, 0) for z in s)).quantile([.1, .25, .5, .75, .9]).values, 2))
import networkx as nx
G = nx.Graph(); G.add_edges_from(zip(T.g1, T.g2)); cc = sorted(nx.connected_components(G), key=len, reverse=True); print("components", len(cc), "largest sizes", [len(x) for x in cc[:8]]); comp = [x for x in cc if "GSE14333" in x][0]; print("GSE14333 component", sorted(comp))
big = N[N.n >= 8].assign(k=lambda x: x.pl.str.len()).sort_values("k", ascending=False).head(8); print(big[["pmid", "year", "journal", "n", "k"]].to_string())
