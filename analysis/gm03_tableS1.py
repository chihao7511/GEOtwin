#!/usr/bin/env python
"""gm03: Table S1 (twin series pairs) as an Excel file. usage: P OUT.xlsx"""
import sys, numpy as np, pandas as pd
P, OUT = sys.argv[1], sys.argv[2]; R = P + "/results/"
A = pd.read_csv(R + "b4c_pairs_annot.tsv", sep="\t"); D = pd.read_csv(R + "b4_declared.tsv", sep="\t")[["g1", "g2", "gse_mention", "gsm_relation", "same_pmid", "declared"]].rename(columns={"same_pmid": "sp"})
A = A.merge(D, on=["g1", "g2"], how="left")
for c in ("declared", "gsm_relation", "gse_mention", "sp"): A[c] = A[c].fillna(False).astype(bool)
T = pd.DataFrame({"Series 1": A.g1, "Series 2": A.g2, "Arrays shared under different accessions": A.n, "Fingerprinted arrays, series 1": A.n1, "Fingerprinted arrays, series 2": A.n2, "Overlap (share of the smaller series)": A.ov.round(3), "Submission year, series 1": A.y1, "Submission year, series 2": A.y2, "Example sample pair": A.ex1 + " = " + A.ex2, "Disease area": A.disease, "Shared contributor or institution": np.where(A.share_contributor, "yes", "no"), "Declared in GEO": np.where(A.declared, "yes", "no"), "Sample relation names the other series": np.where(A.gsm_relation, "yes", "no"), "Series record names the other series": np.where(A.gse_mention, "yes", "no"), "Common registered publication": np.where(A.sp, "yes", "no"), "Third-party papers citing both series": A.papers}).sort_values(["Third-party papers citing both series", "Overlap (share of the smaller series)"], ascending=False)
B = pd.read_csv(R + "b10_pairs_annot.tsv", sep="\t")
U = pd.DataFrame({"Series 1": B.g1, "Series 2": B.g2, "Samples shared under different accessions": B.n, "Fingerprinted samples, series 1": B.n1, "Fingerprinted samples, series 2": B.n2, "Overlap (share of the smaller series)": B.ov.round(3), "Submission year, series 1": B.y1, "Submission year, series 2": B.y2, "Example sample pair": B.ex1 + " = " + B.ex2, "Raw file type, series 1": B.t1, "Raw file type, series 2": B.t2, "Platform, series 1": "GPL" + B.gpl1.astype(str), "Platform, series 2": "GPL" + B.gpl2.astype(str), "Manufacturer": B.maker1}).sort_values("Overlap (share of the smaller series)", ascending=False)
with pd.ExcelWriter(OUT) as w:
    T.to_excel(w, sheet_name="Affymetrix (3,232 pairs)", index=False); U.to_excel(w, sheet_name="Other arrays (115 pairs)", index=False)
print("affy", len(T), "declared", int((T["Declared in GEO"] == "yes").sum()), "cited by >=1", int((T.iloc[:, -1] > 0).sum()), "| other", len(U), "| top", T.iloc[0, :2].tolist(), int(T.iloc[0, -1]))
