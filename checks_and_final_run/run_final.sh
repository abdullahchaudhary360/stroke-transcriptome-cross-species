#!/bin/zsh
# whole final run, no supervision: corrections -> E_final -> all analyses -> numbers -> figures -> manuscript files -> other MacBook.  nohup code/run_final.sh &
cd ~/stroke-transcriptome; PY=~/.venvs/p1/bin/python; R=$PWD/E_final; V=~/stroke-transcriptome/manuscript/v11; F=~/stroke-transcriptome/manuscript/figures-v11
export PATH=~/.local/share/mamba/envs/p1r/bin:~/.local/bin:/opt/homebrew/bin:$PATH PYTHONWARNINGS=ignore
set -e; code/genemap_corr2.sh; $PY code/build_E.py .; set +e
: > E_chain.log; code/chain_side.sh E_final E_chain.log >> E_side.log 2>&1 & SIDE=$!
code/chain_E.sh >> E_chain.log 2>&1; wait $SIDE
code/chain_val2.sh E_final > E_val.log 2>&1; $PY code/val_split.py $R > E_final/logs/val_split.log 2>&1; echo "val_split rc=$?"
$PY code/no56.py $R > E_final/logs/no56.log 2>&1; echo "no56 rc=$?"; $PY code/repeat_eval.py E_final > E_final/logs/repeat.log 2>&1; echo "repeat rc=$?"; $PY code/flow_final.py . $R > E_final/logs/flow.log 2>&1; echo "flow rc=$?"
$PY $V/values.py $R > $V/vals_E.json 2> E_final/logs/values.log; echo "values rc=$?"; $PY code/final_stress.py E_final > E_final/logs/stress.log 2>&1; echo "stress rc=$?"
T="$HOME/data/transfer/Species differences and failed stroke neuroprotection - Paper 1 (final folder)/5 Result tables/E_final (FINAL numbers)"; mkdir -p "$T"
for d in meta meta_out explore6 amend3_out val_seeds sens_array sens_seq sens_nolargest figures flow logs NO56.json GEO_RELEASE_DATES.csv de/DE_INDEX.csv; do rsync -a --exclude sc_gse174574 --exclude "*.npy" $R/$d "$T/"; done; cp $V/vals_E.json "$T/"
tsx push other-computer "$T" -d "~/Desktop/Species differences and failed stroke neuroprotection - Paper 1 (final folder)/5 Result tables"; echo "push rc=$?"
echo ALL_CALC_DONE
