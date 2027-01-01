#!/bin/bash
R=$1; cd $R; V=/mnt/me4_das/hchi/codex_projects/celllabel_audit_20261214/venv/bin/python; RS=/mnt/me4_das/hchi/envs/osr_r44/bin/Rscript; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
while pgrep -u hchi -f "[g]u61_cel_all.py" >/dev/null; do sleep 30; done
for k in 1 2; do $V scripts/gu61_cel_all.py $R 6 > logs/gu61_pass$k.log 2>&1; done
$V scripts/gu67_b4.py $R > logs/gu67.log 2>&1
$V scripts/gu68_gb2.py $R > logs/gu68.log 2>&1
$V - <<P
import json,pandas as pd
T=pd.read_csv("$R/results/b4_twin_series_pairs.tsv",sep="\t");have={json.loads(l)["gse"] for l in open("$R/data/hdr.jsonl")}
s=sorted((set(T.g1)|set(T.g2))-have);open("$R/data/b4_hdr_series.txt","w").write("\n".join(s)+"\n");print("header series",len(s))
P
sed -e 's#matrix_series.txt#b4_hdr_series.txt#; s#data/hdr.jsonl#data/hdr_b4.jsonl#' scripts/gu40h_header.py > scripts/gu40h_b4.py
$V scripts/gu40h_b4.py $R 4 > logs/gu40h_b4.log 2>&1
$V scripts/gu69_b4_declared.py $R > logs/gu69.log 2>&1
$V tool/geotwin.py build --project $R --db tool/geotwin.sqlite --rna tool/rna_index.tsv > logs/tool_build.log 2>&1
$V scripts/gu65_cel_full.py $R 4 > logs/gu65.log 2>&1
nice $RS scripts/gu66_b6_h2h.R $R 16 > logs/gu66.log 2>&1
date > logs/chain3.done
