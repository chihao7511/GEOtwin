import sys, numpy as np, pandas as pd
P = sys.argv[1]; R = P + "/results/"; FD = R + "figdata/"
S = pd.read_csv(FD + "f1_series_affy.tsv", sep="\t"); print("series", len(S), "arrays", S.n.sum(), "dup", S.ndup.sum(), "series with any dup", (S.ndup > 0).sum())
import json; J = json.load(open(R + "b4c_summary.json")); print({k: (v if not isinstance(v, (list, dict)) or len(str(v)) < 300 else "...") for k, v in J.items() if k != "arrays_by_first_year"}); print({y: (v[0], v[1], round(v[2], 3)) if len(v) > 2 else v for y, v in J["arrays_by_first_year"].items()})
A = pd.read_csv(R + "b4c_pairs_annot.tsv", sep="\t"); Dd = pd.read_csv(R + "b4_declared.tsv", sep="\t")[["g1", "g2", "gse_mention", "gsm_relation", "same_pmid", "declared"]].rename(columns={"same_pmid": "sp"}); A = A.merge(Dd, on=["g1", "g2"], how="left"); A["yl"] = np.maximum(A.y1, A.y2)
print("pairs", len(A), "declared", int(A.declared.sum()), "any-kind counts: gsm", int(A.gsm_relation.sum()), "gse", int(A.gse_mention.sum()), "pmid", int(A.sp.sum()))
for lab, m in (("<=2014", A.yl <= 2014), ("2015-2019", (A.yl >= 2015) & (A.yl <= 2019)), (">=2020", A.yl >= 2020), ("2024-2026", A.yl >= 2024)): print(lab, int(m.sum()), int(A[m].declared.sum()), round(A[m].declared.mean(), 3))
print("ov>=.5 declared", int(A[A.ov >= .5].declared.sum()), int((A.ov >= .5).sum()), "| cols", list(A.columns)[:30])
gap = (A.y1 - A.y2).abs(); print("gap median", gap.median(), "same year", int((gap == 0).sum()), "gap>=5", int((gap >= 5).sum()))
