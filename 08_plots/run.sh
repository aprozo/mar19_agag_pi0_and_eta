#!/bin/bash
# Plots of one data set (pi0, eta, world data) or of both energies.
#   bash run.sh <ag158ag|ag123ag>          -> $RESULTS/{pi0,eta,world}
#   bash run.sh <ag158ag|ag123ag> both     1.23 and 1.58 side by side -> $RESULTS_BOTH/{pi0,world,flow,models,mass}
#                                          (needs both productions: binSys tables, injected eta, flowint, systematics)
# Charged pions (CHARGED_DIR): drawn for comparison only.
[ $# -ge 1 ] || { echo "usage: bash run.sh <dataset> [both]"; exit 1; }

export DATASET=$1
what=${2:-dataset}
step_dir=$(dirname $(readlink -f $0))
. $step_dir/../common/env.sh || exit 1
. $R/common/chain.sh

run "mkdir -p $RESULTS"
if [ $what = dataset ]; then
  run_macro $step_dir/plots.C $RESULTS/plots.log $ANA "$CHARGED_DIR" $MODELS $RESULTS/pi0 || exit 1
  run_macro $step_dir/etaPlots.C $RESULTS/etaPlots.log $ANA $RESULTS/eta || exit 1
  run_macro $step_dir/worldPlots.C $RESULTS/worldPlots.log $ANA $R/inputs $RESULTS/world || exit 1
  exit 0
fi

# dataset_value <dataset> <variable>: a location of the other data set
dataset_value() {
  (DATASET=$1; . $R/common/paths.sh; eval echo \$$2)
}
ana_123=$(dataset_value ag123ag ANA)
ana_158=$(dataset_value ag158ag ANA)
results_123=$(dataset_value ag123ag RESULTS)
results_158=$(dataset_value ag158ag RESULTS)
participants_123=$(dataset_value ag123ag NPART_GLAUBER)
participants_158=$(dataset_value ag158ag NPART_GLAUBER)
table=binsys/differential_systematics_smoothed.txt
run "mkdir -p $RESULTS_BOTH"
run_macro $step_dir/pi0Both.C $RESULTS_BOTH/pi0Both.log $ana_123 $ana_158 $results_123/$table $results_158/$table \
  $RESULTS_BOTH/pi0 || exit 1
run_macro $step_dir/worldBoth.C $RESULTS_BOTH/worldBoth.log $ana_123 $ana_158 $R/inputs/world_data.txt \
  $ana_123/eta_injected/eta_for_plots.txt $RESULTS_BOTH/world "$participants_123" "$participants_158" || exit 1
run_macro $step_dir/flowBoth.C $RESULTS_BOTH/flowBoth.log $ana_123/REF/exp.root $ana_123/REF/parameters.conf \
  $ana_158/REF/exp.root $ana_158/REF/parameters.conf $RESULTS_BOTH/flow || exit 1
run_macro $step_dir/flowModels.C $RESULTS_BOTH/models.txt $ana_123/systematics.root $ana_158/systematics.root \
  $MODEL_DIR $MODEL_DIR $ana_123/flowint/flowsys.txt $ana_158/flowint/flowsys.txt $ana_123/flowint/REF.root \
  $ana_158/flowint/REF.root $RESULTS_BOTH/models || exit 1
run_macro $step_dir/massGrid.C $RESULTS_BOTH/massGrid.log $ana_123 $ana_158 $RESULTS_BOTH/mass || exit 1
