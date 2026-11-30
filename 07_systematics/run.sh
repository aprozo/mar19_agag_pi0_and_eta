#!/bin/bash
# Systematic uncertainties from REF and the sets of the chain (SYS_SETS): pi0 (systematics.C), eta (etasys.C),
# per-bin pi0 yields (binSys.C, table and plot in $RESULTS/binsys).
#   bash run.sh <ag158ag|ag123ag>
# Output: $ANA/systematics.{root,log}, $ANA/eta_systematics.{root,log}.
[ $# -ge 1 ] || { echo "usage: bash run.sh <dataset>"; exit 1; }

export DATASET=$1
step_dir=$(dirname $(readlink -f $0))
. $step_dir/../common/env.sh || exit 1
. $R/common/chain.sh

run_macro $step_dir/systematics.C $ANA/systematics.out $ANA
run "grep -v '^$\|Processing' $ANA/systematics.out > $ANA/systematics.log"
run_macro $step_dir/etasys.C $ANA/eta_systematics.out $ANA
run "grep -v '^$\|Processing\|Info in' $ANA/eta_systematics.out > $ANA/eta_systematics.log"
run_macro $step_dir/binSys.C $ANA/binsys.log $ANA $RESULTS/binsys
show_log $ANA/binsys.log "median"
