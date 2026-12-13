#!/bin/zsh
cd ~/stroke-transcriptome; R=$PWD/B_after; PY=~/.venvs/p1/bin/python; mkdir -p $R/logs; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONWARNINGS=ignore
for j in check validate posthoc boot; do s=$(date +%s); (cd $R && $PY p1_amend3.py $R $j --workers 3) > $R/logs/a3_$j.log 2>&1; echo "$j rc=$? $(( $(date +%s)-s ))s"; done; echo VAL_DONE
