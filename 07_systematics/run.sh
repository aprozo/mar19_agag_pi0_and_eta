#!/bin/bash
# Systematic uncertainties from REF and the sets of the chain (SYS_SETS): pi0 (systematics.C), eta (etasys.C),
# per-bin pi0 yields (binSys.C, table and plot in $RESULTS/binsys).
#   bash run.sh <ag158ag|ag123ag>
# Output: $ANA/systematics.{root,log}, $ANA/eta_systematics.{root,log}, $ANA/binsys.log;
#   $RESULTS/binsys/differential_systematics_smoothed.txt (table per (y, pt) bin, read by 08_plots both) and plots.
[ $# -ge 1 ] || { echo "usage: bash run.sh <dataset>"; exit 1; }

export DATASET=$1
step_dir=$(dirname $(readlink -f $0))
. $step_dir/../common/env.sh || exit 1
. $R/common/chain.sh

MACRO_OUTPUT=$ANA/systematics.root run_macro $step_dir/systematics.C $ANA/systematics.out $ANA || exit 1
run "grep -v '^$\|Processing' $ANA/systematics.out > $ANA/systematics.log"
MACRO_OUTPUT=$ANA/eta_systematics.root run_macro $step_dir/etasys.C $ANA/eta_systematics.out $ANA || exit 1
run "grep -v '^$\|Processing\|Info in' $ANA/eta_systematics.out > $ANA/eta_systematics.log"
MACRO_OUTPUT=$RESULTS/binsys/differential_systematics_smoothed.txt run_macro $step_dir/binSys.C $ANA/binsys.log $ANA \
  $RESULTS/binsys || exit 1
show_log $ANA/binsys.log "median"
