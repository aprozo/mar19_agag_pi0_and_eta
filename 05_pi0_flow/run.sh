#!/bin/bash
# pi0 flow (flow.C) of one set, or the integrated flow of all sets with its systematics.
#   bash run.sh <ag158ag|ag123ag> <REF|SET> [exp|sim]   flow of the data (default) or of the simulation (true RP)
#   bash run.sh <ag158ag|ag123ag> integrated            flowInt.C for REF and every set (no own histograms: REF data),
#                                                       fixed REF weights (flowDerive.C), groups (flowSys.C) -> $ANA/flowint
# Needs $ANA/<set>/parameters.conf (04_pi0_yields/run.sh writes it). Output: $ANA/<set>/flow_<exp|sim>.root.
usage="usage: bash run.sh <dataset> <REF|SET> [exp|sim]\n       bash run.sh <dataset> integrated"
[ $# -ge 2 ] || { echo -e "$usage"; exit 1; }

export DATASET=$1
set_name=$2
sample=${3:-exp}
step_dir=$(dirname $(readlink -f $0))
. $step_dir/../common/env.sh || exit 1
. $R/common/chain.sh

if [ $set_name = integrated ]; then
  flow_dir=$ANA/flowint
  run "mkdir -p $flow_dir"
  for flow_set in REF $(chain_sets); do
    MACRO_OUTPUT=$flow_dir/$flow_set.root run_macro $step_dir/flowInt.C $flow_dir/$flow_set.log \
      $ANA/$(histogram_set $flow_set)/exp.root $ANA/$flow_set/parameters.conf $flow_dir/$flow_set.root || exit 1
  done
  in_container "root -l -b -q '$step_dir/flowDerive.C(\"$flow_dir\")' > $flow_dir/flowDerive.log 2>&1" || exit 1
  MACRO_OUTPUT=$flow_dir/flowsys.root run_macro $step_dir/flowSys.C $flow_dir/flowsys.log $flow_dir $DATASET \
    $flow_dir/flowsys.root || exit 1
  run "grep -v '^$\|Processing\|Info in' $flow_dir/flowsys.log > $flow_dir/flowsys.txt"
  exit 0
fi

histogram_dir=$ANA/$(histogram_set $set_name)
MACRO_OUTPUT=$ANA/$set_name/flow_$sample.root run_macro $step_dir/flow.C $ANA/$set_name/flow_$sample.log \
  $histogram_dir/$sample.root $ANA/$set_name/parameters.conf $ANA/$set_name || exit 1
