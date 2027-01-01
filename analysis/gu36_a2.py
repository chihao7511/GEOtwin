#!/usr/bin/env python
"""gu36: A2 sample (seed fixed) + full-text contexts for manual reading."""
import sys, json, re, time, urllib.request, numpy as np, pandas as pd, xml.etree.ElementTree as ET
P = sys.argv[1]; NEED = 60
D = pd.read_csv(f"{P}/results/a1_papers.tsv", sep="\t", dtype=str); D = D[(D.N == "True") & D.pmcid.notna()].sort_values("pmid").reset_index(drop=True)
D = D.iloc[np.random.default_rng(20261222).permutation(len(D))]
T = pd.read_csv(f"{P}/results/a1_twin_series_pairs.tsv", sep="\t"); OV = {f"{r.g1}|{r.g2}": (r.ov, r.n, r.n1, r.n2) for r in T.itertuples()}
def get(u):
    for k in range(5):
        try: return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "research-client/1.0"}), timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
            time.sleep(3 * (k + 1))
        except Exception: time.sleep(3 * (k + 1))
    return b""
OVL = re.compile(r"overlap|duplicat|redundan|same (patient|sample|cohort|individual|subject|tumou?r)s?|superseries|subseries|subset of|non-?independent|not independent|repeated samples|identical samples", re.I)
def blocks(root):
    body = root.find(".//body"); out = []
    for part in [root.find(".//abstract"), body, root.find(".//back")]:
        if part is None: continue
        for e in part.iter():
            if e.tag in ("ref-list",): continue
            if e.tag in ("p", "title", "tr"): out.append((e.tag, re.sub(r"\s+", " ", " ".join(e.itertext())).strip()))
    return out, body is not None and len("".join(body.itertext())) > 3000
got = 0; log = []; o = open(f"{P}/results/a2_contexts.txt", "w")
for r in D.itertuples():
    if got == NEED: break
    b = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{r.pmcid}/fullTextXML"); time.sleep(.3)
    if not b: log.append((r.pmid, r.pmcid, "404" if b is None else "netfail")); continue
    try: B, ok = blocks(ET.fromstring(b))
    except ET.ParseError: log.append((r.pmid, r.pmcid, "parse")); continue
    if not ok: log.append((r.pmid, r.pmcid, "nobody")); continue
    got += 1; log.append((r.pmid, r.pmcid, "used")); pr = r.pairs.split(";"); acc = {a for z in pr for a in z.split("|")}; rx = re.compile(r"\b(" + "|".join(a for a in acc) + r")\b")
    o.write(f"\n##### {got} PMID {r.pmid} {r.pmcid} {r.year} {r.journal} | {r.title}\n")
    for z in sorted(pr, key=lambda z: -OV[z][0])[:6]: o.write(f"  PAIR {z} ov={OV[z][0]:.2f} n_twin={OV[z][1]} sizes={OV[z][2]},{OV[z][3]}\n")
    seen = set(); S = []
    for tag, t in B:
        if t in seen: continue
        seen.add(t)
        if tag == "tr":
            if rx.search(t): S.append("[TAB] " + t[:220])
            continue
        q = re.split(r"(?<=[.;])\s+(?=[A-Z(])", t)
        for s in q:
            if s in seen: continue
            if rx.search(s): seen.add(s); S.append(("[" + tag + "] ") + s[:420])
            elif OVL.search(s) and re.search(r"dataset|data set|cohort|GSE|series|sample|patient", s) and not re.search(r"overlapp?(ing|ed)? (genes|DEG|between DEG)|Venn", s): seen.add(s); S.append("[OVL?] " + s[:300])
    o.write("\n".join(S)[:3600] + "\n")
pd.DataFrame(log, columns=["pmid", "pmcid", "status"]).to_csv(f"{P}/results/a2_sample_log.tsv", sep="\t", index=False); print(got, pd.Series([x[2] for x in log]).value_counts().to_dict()); print("A2_DONE")
