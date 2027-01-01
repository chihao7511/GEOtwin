#!/usr/bin/env python
"""gm02: are the extracted C4 values printed in the source text, and how near to the series accession? usage: P"""
import sys, re, pandas as pd, numpy as np
P = sys.argv[1]
R = pd.read_csv(f"{P}/results/c4_series_metrics.tsv", sep="\t", dtype={"pmid": str}); D = pd.read_csv(f"{P}/results/c4_paper_d.tsv", sep="\t", dtype={"pmid": str})
R = R[R.pmid.isin(D.pmid) & R.cls.isin(["overlap", "clean"]) & (R.affy | (R.cls == "overlap"))]
def forms(v):
    s = set()
    for d in (1, 2, 3, 4):
        t = f"{v:.{d}f}"
        if abs(float(t) - v) < 1e-9: s |= {t, t.lstrip("0")}
    p = v * 100
    for d in (0, 1, 2):
        t = f"{p:.{d}f}"
        if abs(float(t) - p) < 1e-7: s.add(t + "%"); s.add(t + " %")
    if abs(v - 1) < 1e-9: s |= {"1.0", "1.00", "1.000", "100%", "= 1", "=1", "of 1", "was 1", "is 1"}
    return s
n = found = near600 = near2000 = 0; miss = []
for p, G in R.groupby("pmid"):
    try: T = open(f"{P}/data/c4_txt/{p}.txt", errors="replace").read()
    except FileNotFoundError: miss.append((p, "no text")); continue
    for a, v in G[["series", "value"]].drop_duplicates().itertuples(index=False):
        n += 1; pos = [m.start() for f in forms(v) for m in re.finditer(r"(?<![\d.])" + re.escape(f) + r"(?!\d)", T)]
        if not pos: miss.append((p, a, v)); continue
        found += 1; ap = [m.start() for m in re.finditer(re.escape(a) + r"(?!\d)", T)]
        d = min((abs(x - y) for x in pos for y in ap), default=10**9); near600 += d <= 600; near2000 += d <= 2000
print(f"papers {R.pmid.nunique()}; series-value pairs {n}; value printed in the text {found}; within 600 characters of the accession {near600}; within 2,000 {near2000}"); print("not found:", miss[:20])
