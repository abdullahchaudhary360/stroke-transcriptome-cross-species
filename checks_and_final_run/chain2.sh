#!/bin/zsh
# later steps for one folder (needs chain.sh finished):  chain2.sh <folder>
cd ~/stroke-transcriptome; R=$PWD/$1; PY=~/.venvs/p1/bin/python; export PATH=~/.local/share/mamba/envs/p1r/bin:$PATH OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONWARNINGS=ignore PYTHONIOENCODING=utf-8
step(){ n=$1; shift; s=$(date +%s); (cd $R && "$@") > $R/logs/$n.log 2>&1; echo "$n rc=$? $(( $(date +%s)-s ))s"; }
step deconv Rscript deconv_p1.R $R $PWD/code/BRETIGEA_1.0.3.tar.gz
step deconv_meta $PY deconv_meta_p1.py $R
step explore6_a $PY explore6_a_p1.py $R
step explore6_b $PY explore6_b_p1.py $R
step explore6_c2 $PY explore6_c2_p1.py $R
step progeny100 $PY ../code/progeny_top.py $R
step figdata $PY figdata_p1.py $R
for s in array:P1_PLATFORM=array seq:P1_PLATFORM=seq nolargest:P1_DROP_LARGEST=1; do step sens_${s%%:*} env ${s#*:} P1_TISSUE=brain P1_OUT=sens_${s%%:*} $PY run_meta_p1.py $R; done
for j in thresholds holm macaque h4matched bh; do step a3_$j $PY p1_amend3.py $R $j; done
step bench $PY amend1b_p1.py $R all
echo CHAIN2_DONE $1
