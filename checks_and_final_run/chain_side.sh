#!/bin/zsh
# single-cell and protein analyses that depend on the core genes; starts when the core step of chain.sh has written them
cd ~/stroke-transcriptome; R=$PWD/$1; export OMP_NUM_THREADS=2 PYTHONIOENCODING=utf-8
until grep -q "core rc=0" $2; do sleep 60; done
uv run --no-project --with pandas --with scipy --with openpyxl python -I code/pride_concordance.py $R > $R/logs/pride.log 2>&1; echo "pride rc=$?"
uv run --no-project --python 3.12 --with scanpy==1.12.6 --with leidenalg --with igraph --with anndata==0.13.5 python -W ignore $R/explore6_c_p1.py $R > $R/logs/explore6_c.log 2>&1; echo "explore6_c rc=$?"
echo SIDE_DONE
