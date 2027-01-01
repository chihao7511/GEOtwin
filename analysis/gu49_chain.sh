#!/bin/bash
R=$1; cd $R; V=/mnt/me4_das/hchi/codex_projects/celllabel_audit_20261214/venv/bin/python; RS=/mnt/me4_das/hchi/envs/osr_r44/bin/Rscript; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
while pgrep -u hchi -f "gu40m2*_matrix.py" >/dev/null; do sleep 15; done
nice $V scripts/gu40m_matrix.py $R 4 > logs/gu40m_pass2.log 2>&1
rm -f data/matrix/*.part data/matrix/*.part2
nice $V scripts/gu41_parse.py $R 10 > logs/gu41.log 2>&1; nice $V scripts/gu41b_index.py $R > logs/gu41b.log 2>&1
nice $RS scripts/gu48_u5b.R $R 12 > logs/gu48.log 2>&1 &
nice $RS scripts/gu44_h2h.R $R 8 > logs/gu44.log 2>&1 &
nice $RS scripts/gu45_null.R $R 14 > logs/gu45.log 2>&1 &
wait; date > logs/chain2.done
