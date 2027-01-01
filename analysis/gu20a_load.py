#!/usr/bin/env python
"""gu20a: ENA tsv -> integer-coded runs (12 procs) -> experiment table. Same definitions as gu20_ena_key.py."""
import sys, glob, json, time, numpy as np, pandas as pd, pyarrow as pa, pyarrow.csv as pc
from multiprocessing import Pool
P = sys.argv[1]; t0 = time.time()
cols = ["run_accession", "experiment_accession", "study_accession", "sample_accession", "tax_id", "read_count", "base_count", "library_layout", "library_strategy", "library_source", "instrument_platform", "first_public", "experiment_alias"]
def code(s):
    s = s.fillna("").astype(str); pre = s.str.extract(r"^([A-Z]+)", expand=False).fillna(""); num = pd.to_numeric(s.str.extract(r"(\d+)$", expand=False), errors="coerce").fillna(0).astype(np.int64)
    m = {"SRX": 1, "ERX": 2, "DRX": 3, "PRJNA": 1, "PRJEB": 2, "PRJDB": 3, "SAMN": 1, "SAMEA": 2, "SAMD": 3}; p = pre.map(m).fillna(9).astype(np.int64); return (p * 10**12 + num).to_numpy()
def one(f):
    raw = sum(1 for _ in open(f, "rb")) - 1
    if raw <= 0: return None
    t = pc.read_csv(f, parse_options=pc.ParseOptions(delimiter="\t", quote_char=False), convert_options=pc.ConvertOptions(include_columns=cols, column_types={c: pa.string() for c in cols})); d = t.to_pandas(); assert len(d) == raw, (f, len(d), raw)
    o = pd.DataFrame({"exp": code(d.experiment_accession), "study": code(d.study_accession), "sample": code(d.sample_accession), "tax": pd.to_numeric(d.tax_id, errors="coerce").fillna(0).astype(np.int64), "reads": pd.to_numeric(d.read_count, errors="coerce").fillna(0).astype(np.int64), "bases": pd.to_numeric(d.base_count, errors="coerce").fillna(0).astype(np.int64), "paired": (d.library_layout == "PAIRED"), "year": pd.to_numeric(d.first_public.str[:4], errors="coerce").fillna(0).astype(np.int16)})
    o["gsm"] = pd.to_numeric(d.experiment_alias.astype(str).str.extract(r"^GSM(\d+)", expand=False), errors="coerce").fillna(0).astype(np.int64)
    for c in ["library_strategy", "library_source", "instrument_platform"]: o[c] = d[c].fillna("NA").astype("category")
    return o
if __name__ == "__main__":
    fs = sorted(glob.glob(f"{P}/data/ena/ena_*.tsv"), key=lambda f: -__import__("os").path.getsize(f))
    with Pool(16) as p: parts = [x for x in p.imap_unordered(one, fs) if x is not None]
    from pandas.api.types import union_categoricals
    for c in ["library_strategy", "library_source", "instrument_platform"]:
        u = union_categoricals([x[c] for x in parts]).categories
        for x in parts: x[c] = x[c].cat.set_categories(u)
    R = pd.concat(parts, ignore_index=True); print("runs", len(R), round(time.time() - t0), flush=True)
    h = R[(R.tax == 9606) & (R.instrument_platform == "ILLUMINA") & (R.library_strategy == "RNA-Seq")]; he = h[h.reads >= 1_000_000]
    u = he[["reads", "bases", "sample"]].drop_duplicates(); n = u.groupby(["reads", "bases"]).size(); multi = n[n > 1].index; cand = pd.MultiIndex.from_frame(he[["reads", "bases"]]).isin(multi).sum()
    res = {"runs": len(R), "human_illumina_rnaseq_runs": len(h), "runs_ge1M": len(he), "candidate_runs": int(cand), "phillips": {"runs": 2346222, "candidates": 64338}}; print(json.dumps(res), flush=True); json.dump(res, open(f"{P}/results/u1a_prescreen.json", "w"))
    R = R.sort_values("exp", kind="stable"); g = R.groupby("exp", sort=False); E = g[["study", "sample", "tax", "paired", "library_strategy", "library_source", "year", "gsm"]].first(); s = g[["reads", "bases"]].sum(); E["reads"] = s.reads; E["bases"] = s.bases; E = E.reset_index(); E.to_parquet(f"{P}/data/ena_experiments.parquet"); print("experiments", len(E), "with GSM", int((E.gsm > 0).sum()), round(time.time() - t0), "LOAD_DONE", flush=True)
