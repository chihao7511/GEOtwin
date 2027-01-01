#!/usr/bin/env python
"""gu20: U1 (report only). Experiment-level key (tax, layout, sum reads, sum bases); cross-study matches; chance collisions by near-miss offsets; ARCHS4 cross-validation; comparison with Phillips prescreen."""
import sys, glob, json, re, pickle, itertools, collections, numpy as np, pandas as pd, h5py
P, OLD, A4 = sys.argv[1], sys.argv[2], sys.argv[3]
cols = ["run_accession", "experiment_accession", "study_accession", "sample_accession", "tax_id", "read_count", "base_count", "library_layout", "library_strategy", "library_source", "instrument_platform", "first_public", "experiment_alias"]
fs = sorted(glob.glob(f"{P}/data/ena/ena_*.tsv")); parts = []
for f in fs:
    try: d = pd.read_csv(f, sep="\t", usecols=cols, dtype=str, engine="pyarrow")
    except Exception as e:
        if sum(1 for _ in open(f)) <= 1: continue
        d = pd.read_csv(f, sep="\t", usecols=cols, dtype=str, quoting=3, on_bad_lines="skip")
    d["read_count"] = pd.to_numeric(d.read_count, errors="coerce").fillna(0).astype(np.int64); d["base_count"] = pd.to_numeric(d.base_count, errors="coerce").fillna(0).astype(np.int64)
    for c in ["library_layout", "library_strategy", "library_source", "instrument_platform", "tax_id"]: d[c] = d[c].astype("category")
    d["year"] = d.first_public.str[:4].astype("category"); d = d.drop(columns="first_public"); parts.append(d)
R = pd.concat(parts, ignore_index=True); del parts
for c in ["library_layout", "library_strategy", "library_source", "instrument_platform", "tax_id", "year"]: R[c] = R[c].astype(str).astype("category")
print("runs", len(R), "files", len(fs), flush=True); res = {"runs": int(len(R))}
# Phillips-style prescreen: human, Illumina, RNA-Seq runs; >=1M reads; same (reads, bases) as a run of a different sample
h = R[(R.tax_id == "9606") & (R.instrument_platform == "ILLUMINA") & (R.library_strategy == "RNA-Seq")]; he = h[h.read_count >= 1_000_000]
k = he.groupby(["read_count", "base_count"]).sample_accession.transform("nunique"); res["phillips_like"] = {"human_illumina_rnaseq_runs": int(len(h)), "runs_ge1M": int(len(he)), "candidate_runs": int((k > 1).sum()), "phillips_reported": {"runs": 2346222, "candidates": 64338}}
print(json.dumps(res["phillips_like"]), flush=True)
# experiment level
E = R.groupby("experiment_accession", sort=False).agg(reads=("read_count", "sum"), bases=("base_count", "sum"), nrun=("run_accession", "size"), study=("study_accession", "first"), sample=("sample_accession", "first"), tax=("tax_id", "first"), layout=("library_layout", "first"), strategy=("library_strategy", "first"), source=("library_source", "first"), year=("year", "first"), alias=("experiment_alias", "first")).reset_index()
print("experiments", len(E), flush=True); E["elig"] = (E.reads >= 1_000_000) & (E.bases > 0); X = E[E.elig].copy(); res["experiments"] = int(len(E)); res["eligible_experiments"] = int(len(X))
X["fixed"] = (X.bases % X.reads == 0); X["L"] = np.where(X.fixed, X.bases // X.reads, -1)
kc = ["tax", "layout", "reads", "bases"]; X["gsz"] = X.groupby(kc, observed=True).reads.transform("size"); X["gstud"] = X.groupby(kc, observed=True).study.transform("nunique"); X["gsamp"] = X.groupby(kc, observed=True)["sample"].transform("nunique")
X["dup_cross_study"] = X.gstud > 1; X["dup_any"] = X.gsz > 1
# chance collisions (fixed-length only): cross-study pairs at read offsets 1..10 within (tax, layout, L)
F = X[X.fixed]; c1 = F.groupby(["tax", "layout", "L", "reads", "study"], observed=True).size().rename("c").reset_index(); tot = c1.groupby(["tax", "layout", "L", "reads"], observed=True).c.sum().rename("C").reset_index()
def cross_pairs(d):
    if d == 0:
        a = tot.assign(p=tot.C * tot.C); b = c1.assign(p=c1.c * c1.c); return (a.p.sum() - b.p.sum()) / 2
    t2 = tot.assign(reads=tot.reads - d).rename(columns={"C": "C2"}); a = tot.merge(t2, on=["tax", "layout", "L", "reads"]); s2 = c1.assign(reads=c1.reads - d).rename(columns={"c": "c2"}); b = c1.merge(s2, on=["tax", "layout", "L", "reads", "study"]); return float((a.C * a.C2).sum() - (b.c * b.c2).sum())
obs = cross_pairs(0); nm = [cross_pairs(d) for d in range(1, 11)]; res["fixed_len_cross_study_pairs"] = {"exact": float(obs), "near_miss_per_offset": nm, "expected_chance": float(np.mean(nm)), "fdr": float(np.mean(nm) / max(obs, 1))}
V = X[~X.fixed]; cv = V.groupby(kc + ["study"], observed=True).size().rename("c").reset_index(); tv = cv.groupby(kc, observed=True).c.sum(); res["variable_len_cross_study_pairs"] = float(((tv ** 2).sum() - (cv.c ** 2).sum()) / 2)
print(json.dumps({k: res[k] for k in ["fixed_len_cross_study_pairs", "variable_len_cross_study_pairs"]}), flush=True)
def tab(by):
    g = X.groupby(by, observed=True).agg(elig=("reads", "size"), dup_cross_study=("dup_cross_study", "sum"), dup_any=("dup_any", "sum"), gbases_dup_cross=("bases", lambda s: 0)).reset_index(); g["rate_cross"] = (g.dup_cross_study / g.elig).round(5); return g.drop(columns="gbases_dup_cross").sort_values("elig", ascending=False)
ts = tab("strategy"); ts.to_csv(f"{P}/results/u1_by_strategy.tsv", sep="\t", index=False); ty = tab("year").sort_values("year"); ty.to_csv(f"{P}/results/u1_by_year.tsv", sep="\t", index=False); tsrc = tab("source"); tsrc.to_csv(f"{P}/results/u1_by_source.tsv", sep="\t", index=False)
print(ts.head(14).to_string(index=False)); print(tsrc.head(10).to_string(index=False)); print(ty.to_string(index=False), flush=True)
res["all"] = {"eligible": int(len(X)), "dup_cross_study": int(X.dup_cross_study.sum()), "dup_any": int(X.dup_any.sum()), "bases_in_cross_study_dups_Tb": float(X.bases[X.dup_cross_study].sum() / 1e12), "bases_eligible_Tb": float(X.bases.sum() / 1e12)}
# per-strategy fixed-length FDR for the 8 largest strategies
fd = {}
for st in ts.strategy.head(8):
    Fs = F[F.strategy == st]; c1 = Fs.groupby(["tax", "layout", "L", "reads", "study"], observed=True).size().rename("c").reset_index(); tot = c1.groupby(["tax", "layout", "L", "reads"], observed=True).c.sum().rename("C").reset_index(); o = cross_pairs(0); n_ = np.mean([cross_pairs(d) for d in range(1, 6)]); fd[st] = {"exact_pairs": float(o), "chance_pairs": float(n_), "fdr": float(n_ / max(o, 1)), "fixed_share_of_dups": float(Fs.dup_cross_study.sum() / max(X[X.strategy == st].dup_cross_study.sum(), 1))}
res["fdr_by_strategy"] = fd; print(json.dumps(fd, indent=1), flush=True)
# ARCHS4 human cross-validation
X["gsm"] = X.alias.astype(str).str.extract(r"^(GSM\d+)", expand=False); G = X[X.gsm.notna()].drop_duplicates("gsm").set_index("gsm")
f = h5py.File(f"{A4}/human_gene_v2.latest.h5", "r"); s = f["meta/samples"]; elig = np.load(f"{OLD}/data/elig_human.npy"); gsm = np.array([x.decode() for x in s["geo_accession"][:]])[elig]; fp = np.load(f"{OLD}/data/fp_human.npz")["h"][elig]; ser = np.array([x.decode() for x in s["series_id"][:]])[elig]
A = pd.DataFrame({"gsm": gsm, "h": fp, "ser": ser}); A["n"] = A.groupby("h").h.transform("size"); key = G[["tax", "layout", "reads", "bases", "study"]]; A = A.join(key, on="gsm"); A["in_ena"] = A.reads.notna()
tw = A[A.n > 1]; rec_n = rec_hit = rec_miss = 0
for _, g in tw.groupby("h"):
    for i, j in itertools.combinations(range(min(len(g), 40)), 2):
        a, b = g.iloc[i], g.iloc[j]
        if set(a.ser.split(",")) & set(b.ser.split(",")): continue
        if not (a.in_ena and b.in_ena): rec_miss += 1; continue
        rec_n += 1; rec_hit += int(a.reads == b.reads and a.bases == b.bases)
res["archs4_recall"] = {"cross_series_exact_pairs_both_in_ena": rec_n, "key_match": rec_hit, "recall": round(rec_hit / max(rec_n, 1), 4), "pairs_not_mapped": rec_miss, "archs4_elig_in_ena": int(A.in_ena.sum()), "archs4_elig": int(len(A))}
Ae = A[A.in_ena].copy(); Ae["kg"] = Ae.groupby(["tax", "layout", "reads", "bases"], observed=True).h.transform("size"); Ae["ks"] = Ae.groupby(["tax", "layout", "reads", "bases"], observed=True).study.transform("nunique"); cand = Ae[(Ae.kg > 1) & (Ae.ks > 1)]
nc = pd.read_parquet(f"{OLD}/results/near_candidates_human.parquet"); nearset = set(map(tuple, np.sort(nc.loc[(nc.D <= 0.006) & (nc.G >= 200), ["gsm1", "gsm2"]].to_numpy(), axis=1)))
pn = same = nr = 0
for _, g in cand.groupby(["tax", "layout", "reads", "bases"], observed=True):
    for i, j in itertools.combinations(range(min(len(g), 40)), 2):
        a, b = g.iloc[i], g.iloc[j]
        if a.study == b.study: continue
        pn += 1
        if a.h == b.h: same += 1
        elif tuple(sorted((a.gsm, b.gsm))) in nearset: nr += 1
res["archs4_precision"] = {"cross_study_key_pairs": pn, "identical_counts": same, "near_identical": nr, "precision": round((same + nr) / max(pn, 1), 4)}
print(json.dumps({k: res[k] for k in ["all", "archs4_recall", "archs4_precision"]}, indent=1), flush=True)
json.dump(res, open(f"{P}/results/u1_summary.json", "w"), indent=1); X[X.dup_cross_study][["experiment_accession", "study", "sample", "tax", "layout", "strategy", "source", "reads", "bases", "year", "alias"]].to_parquet(f"{P}/results/u1_cross_study_dups.parquet"); print("U1_DONE")
