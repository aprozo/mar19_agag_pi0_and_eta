#!/bin/bash
# pi0 yields of one set (yields.C), from the pair histograms of the set (or of REF when the set has none of its own).
#   bash run.sh <ag158ag|ag123ag> <REF|SET|sim_<sample>>
# REF: $ANA/REF/parameters.conf as written by the histogram step; SET: parameters.conf written here (REF + set lines);
# sim_<sample>: REF data with one simulation sample alone (REF/sim_<sample>.root): reference of the track-angle sets.
# Output: $ANA/<set>/yields.root, yields.log.
usage="usage: bash run.sh <dataset> <REF|SET|sim_<sample>>"
[ $# -ge 2 ] || { echo "$usage"; exit 1; }

export DATASET=$1
set_name=$2
step_dir=$(dirname $(readlink -f $0))
. $step_dir/../common/env.sh || exit 1
. $R/common/chain.sh

set_dir=$ANA/$set_name
if [[ $set_name == sim_* ]]; then
  # one simulation sample alone, REF data and parameters
  run "mkdir -p $set_dir"
  run "cp $ANA/REF/parameters.conf $set_dir/"
  exp_file=$ANA/REF/exp.root
  sim_file=$ANA/REF/sim_${set_name#sim_}.root
else
  histogram_dir=$ANA/$(histogram_set $set_name)
  if [ $set_name != REF ]; then write_parameters $set_dir $(histogram_set $set_name) "$(set_lines $set_name)"; fi
  exp_file=$histogram_dir/exp.root
  sim_file=$histogram_dir/sim.root
fi
MACRO_OUTPUT=$set_dir/yields.root run_macro $step_dir/yields.C $set_dir/yields.log $exp_file $sim_file $set_dir/parameters.conf \
  $set_dir || exit 1
show_log $set_dir/yields.log "N(4pi) =.*generated\|closure, fitted\|beta-cut eff"
