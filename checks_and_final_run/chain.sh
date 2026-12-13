#!/bin/zsh
# full downstream chain for one analysis folder:  chain.sh <folder>
cd ~/stroke-transcriptome; R=$PWD/$1; PY=~/.venvs/p1/bin/python; mkdir -p $R/logs; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONWARNINGS=ignore
step(){ n=$1; shift; s=$(date +%s); (cd $R && "$@") > $R/logs/$n.log 2>&1; echo "$1 $n rc=$? $(( $(date +%s)-s ))s"; }
step run_meta $PY run_meta_p1.py $R
step core $PY amend1_p1.py $R core
step h1 $PY amend1_p1.py $R h1
step cellclass $PY cellclass_concordance_p1.py $R $R/meta/MARKERS_McKenzie2018_BRETIGEA103_top50.tsv
step metareg $PY metareg_p1.py $R
step h4 $PY h4_spec_p1.py $R $R/meta/H4_FINAL.csv
step extra $PY extra_p1.py $R
echo CHAIN_DONE $1
