#!/bin/bash
R=/mnt/me4_das/hchi/codex_projects/geotwin_as_upgrade_20261220; cd $R; PY=/mnt/me4_das/hchi/codex_projects/celllabel_audit_20261214/venv/bin/python
while kill -0 $(cat logs/gu31.pid) 2>/dev/null; do sleep 5; done
for i in 1 2; do $PY scripts/gu31_cel.py $R 6 > logs/gu31_pass$i.log 2>&1; done
$PY scripts/gu32_a1.py $R > logs/gu32.log 2>&1; (cd scripts && $PY gu33_gb.py $R) > logs/gu33.log 2>&1; echo CHAIN_DONE > logs/chain.done
