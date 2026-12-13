#!/bin/zsh
# everything for E_final except the held-out validation and the long bootstrap (chain_val2.sh)
cd ~/stroke-transcriptome; code/chain.sh E_final; code/chain2.sh E_final; echo FINAL_DONE
