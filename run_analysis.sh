#!/bin/bash
# The analysis chain of one data set, stage by stage (virgo host shell; ROOT runs in the container).
#   ./run_analysis.sh <ag158ag|ag123ag> <stage>          DRY=1: print the commands only
# Each stage calls the run.sh of the step folders in order; each run.sh also works by hand (usage without arguments).
# A failing step stops the stage. Settings and locations of a data set: datasets/<ds>.conf.
# Stages, in production order:
#   dst      own SMASH simulation with the data ECAL settings -> photon trees (01);
#            injected eta (ETA_INJECTED): HGeant, DSTs, trees
#   trees    data and embedding photon trees, gen2.3 sim trees where used (02); tree lists
#   hists    REF pair histograms: simulation, embedding -> photon-efficiency ratio -> data (03); injected-eta simulation
#   ana      REF: pi0 yields (04), flow (05), eta and eta flow (06); TRACK_ANGLE_SIM alone (track-angle reference)
#   sets     pair histograms of every set with its own cuts (03)
#   sys      yields, flow, eta of every set; eta extraction variations; systematics (07); integrated flow (05);
#            injected-eta yield (06)
#   plots    plots of the data set (08)
#   both     plots of both energies (08; needs both productions; either data set argument)
# The stages are one function, read completely before it runs: the script can be edited while a stage runs.
stages="dst trees hists ana sets sys plots both"
if [ $# -ne 2 ]; then echo "usage: ./run_analysis.sh <ag158ag|ag123ag> <stage>"; echo "stages: $stages"; exit 1; fi

export DATASET=$1
stage=$2
export DRY
repository=$(dirname $(readlink -f $0))
. $repository/common/env.sh || exit 1
. $repository/common/chain.sh
simulation=$repository/01_simulation_dst
trees=$repository/02_photon_trees
histograms=$repository/03_pair_histograms
yields=$repository/04_pi0_yields
flow=$repository/05_pi0_flow
eta=$repository/06_eta
systematics=$repository/07_systematics
plots=$repository/08_plots

# step <command> <argument>...: run a step, stop the chain when it fails
step() {
  "$@" && return 0
  echo "=== failed: $*"
  exit 1
}
# wait_steps: wait for the steps started with in_background, stop the chain when one failed
wait_steps() {
  wait_background && return 0
  echo "=== a background step failed"
  exit 1
}
# own_productions <list of name:input list:inputs per job>: one 01 production per entry, in the background
own_productions() {
  local entry name inputs inputs_per_job
  for entry in $1; do
    IFS=: read -r name inputs inputs_per_job <<< "$entry"
    INPUTS=$inputs NPER=${inputs_per_job:-10} KEEP_DST=$2 in_background bash $simulation/run.sh $DATASET $name missing
  done
  wait_steps
}

# run_stage <stage>: the steps of a stage
run_stage() {
  case $1 in
  dst)
    own_productions "$SIM_PRODUCTIONS" 1
    if [ "$ETA_INJECTED" = 1 ]; then
      step bash $simulation/hgeant/run.sh $DATASET 1 $ETA_HGEANT_FILES
      own_productions "$ETA_PRODUCTIONS" 0
    fi
    step bash $simulation/run.sh $DATASET lists ;;
  trees)
    in_background bash $trees/run.sh $DATASET exp
    in_background bash $trees/run.sh $DATASET emb
    if [[ " $SIM_SAMPLES " == *" gen23 "* ]]; then in_background bash $trees/run.sh $DATASET gen23; fi
    wait_steps ;;
  hists)
    in_background bash $histograms/run.sh $DATASET set REF
    if [ "$ETA_INJECTED" = 1 ]; then in_background bash $histograms/run.sh $DATASET eta; fi
    wait_steps ;;
  ana)
    step bash $yields/run.sh $DATASET REF
    step bash $flow/run.sh $DATASET REF exp
    step bash $flow/run.sh $DATASET REF sim
    step bash $eta/run.sh $DATASET REF
    step bash $eta/run.sh $DATASET flow
    if [ -n "$TRACK_ANGLE_SIM" ]; then
      step bash $yields/run.sh $DATASET sim_$TRACK_ANGLE_SIM
      step bash $eta/run.sh $DATASET sim_$TRACK_ANGLE_SIM
    fi ;;
  sets)
    for set_name in $(chain_sets); do
      if set_needs_histograms $set_name; then in_background bash $histograms/run.sh $DATASET set $set_name; fi
    done
    wait_steps ;;
  sys)
    for set_name in $(chain_sets); do
      step bash $yields/run.sh $DATASET $set_name
      step bash $flow/run.sh $DATASET $set_name exp
      step bash $eta/run.sh $DATASET $set_name
    done
    step bash $eta/run.sh $DATASET variations
    step bash $systematics/run.sh $DATASET
    step bash $flow/run.sh $DATASET integrated
    step bash $eta/run.sh $DATASET injected ;;
  plots)
    step bash $plots/run.sh $DATASET ;;
  both)
    step bash $plots/run.sh $DATASET both ;;
  *)
    echo "stages: $stages"; exit 1 ;;
  esac
}

if [ -z "$DRY" ]; then mkdir -p $ANA $RESULTS; fi
stage_banner "$DATASET ($LABEL): $stage"
run_stage $stage; exit $?
