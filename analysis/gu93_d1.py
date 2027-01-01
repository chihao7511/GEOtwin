#!/usr/bin/env python
"""gu93 D1: public declaration rate for non-Affymetrix raw-file twin series pairs (same rules as U4a). report only. usage: P"""
import sys, json, re, collections, pandas as pd
P = sys.argv[1]; txt = collections.defaultdict(str); srel = collections.defaultdict(str); own = collections.defaultdict(set); I = {}
for l in open(f"{P}/data/gse_info.jsonl"): x = json.loads(l); I[x["gse"]] = x
for l in open(f"{P}/data/hdr_b10.jsonl"):
    h = json.loads(l); g = h["gse"]
    if "ser" not in h: continue
    txt[g] += " ".join(" ".join(v) for k, v in h["ser"].items() if k in ("relation", "summary", "overall_design", "title")) + " "
    for k, v in h["sam"]:
        if k == "geo_accession": own[g] |= set(v)
        elif k in ("relation", "description", "source_name_ch1") or k.startswith("characteristics"): srel[g] += " ".join(v) + " "
T = pd.read_csv(f"{P}/results/b10_pairs_annot.tsv", sep="\t"); ids = {g: set(re.findall(r"GS[EM]\d+", txt[g] + srel[g])) for g in set(T.g1) | set(T.g2)}; pm = lambda a: set(str(p) for p in (I.get(a, {}).get("pmids") or [])); rows = []
for r in T.itertuples():
    a, b = r.g1, r.g2; rows.append((b in ids[a] or a in ids[b], bool(ids[a] & (own[b] - own[a]) or ids[b] & (own[a] - own[b])), bool(pm(a) & pm(b)), bool(own[a]) and bool(own[b])))
T[["gse_mention", "gsm_relation", "same_pmid", "hdr_ok"]] = rows; T["declared"] = T.gse_mention | T.gsm_relation | T.same_pmid; T.to_csv(f"{P}/results/b10_declared.tsv", sep="\t", index=False); K = T[T.hdr_ok]
print("pairs", len(T), "headers ok", len(K), {c: f"{int(K[c].sum())} ({K[c].mean():.3f})" for c in ("declared", "gse_mention", "gsm_relation", "same_pmid")}); print("ov>=0.5:", int(K[K.ov >= .5].declared.sum()), "/", int((K.ov >= .5).sum())); print(K.groupby("maker1").declared.agg(["sum", "size"]).to_dict("index"))
