#!/bin/bash
# The analysis chain of one data set, stage by stage (virgo host shell; ROOT runs in the container).
#   ./run_analysis.sh <ag158ag|ag123ag> <stage>          DRY=1: print the commands only
# Each stage calls the run.sh of the step folders in order; each run.sh also works by hand (usage without arguments).
# Settings and locations of a data set: datasets/<ds>.conf; calibration tables, beta windows, quality list: inputs.
# Stages, in production order:
#   dst      own SMASH simulation with the data ECAL settings -> photon trees (01);
#            injected eta (ETA_INJECTED): HGeant, DSTs, trees
#   trees    data and embedding photon trees, gen2.3 sim trees where used (02); tree lists
#   hists    REF pair histograms: simulation, embedding -> photon-efficiency ratio -> data (03); injected-eta simulation
#   ana      REF: pi0 yields (04), flow (05), eta and eta flow (06); TRKANG_SIM alone (track-angle reference)
#   sets     pair histograms of every set with its own cuts (03)
#   sys      yields, flow, eta of every set; eta extraction variations; systematics (07); integrated flow (05);
#            injected-eta yield (06)
#   plots    plots of the data set (08)
#   both     plots of both energies (08; needs both productions; either data set argument)
# Long stages: run from a copy, bash rereads edited files (cp run_analysis.sh x.sh; nohup bash x.sh <ds> <stage> &).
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
[ -z "$DRY" ] && mkdir -p $WORK $ANA $RESULTS
stage_banner "$DATASET ($LABEL): $stage"

case $stage in
dst)
  for production in $SIM_PRODUCTIONS; do
    INPUTS=${production#*:} NPER=10 in_background bash $simulation/run.sh $DATASET ${production%%:*}
  done
  wait
  if [ "$ETA_INJECTED" = 1 ]; then
    bash $simulation/hgeant/run.sh $DATASET eta 1 $ETA_HGEANT_FILES
    for production in $ETA_PRODUCTIONS; do
      INPUTS=${production#*:} NPER=10 KEEP_DST=0 in_background bash $simulation/run.sh $DATASET ${production%%:*} all
    done
    wait
  fi
  bash $simulation/run.sh $DATASET lists ;;
trees)
  in_background bash $trees/run.sh $DATASET exp
  in_background bash $trees/run.sh $DATASET emb
  if [[ " $SIMS " == *" gen23 "* ]]; then in_background bash $trees/run.sh $DATASET mg; fi
  wait ;;
hists)
  in_background bash $histograms/run.sh $DATASET set REF
  if [ "$ETA_INJECTED" = 1 ]; then in_background bash $histograms/run.sh $DATASET eta; fi
  wait ;;
ana)
  bash $yields/run.sh $DATASET REF
  bash $flow/run.sh $DATASET REF exp
  bash $flow/run.sh $DATASET REF sim
  bash $eta/run.sh $DATASET REF
  bash $eta/run.sh $DATASET flow
  if [ -n "$TRKANG_SIM" ]; then
    bash $yields/run.sh $DATASET sim_$TRKANG_SIM
    bash $eta/run.sh $DATASET sim_$TRKANG_SIM
  fi ;;
sets)
  for set_name in $(chain_sets); do
    if set_needs_histograms $set_name; then in_background bash $histograms/run.sh $DATASET set $set_name; fi
  done
  wait ;;
sys)
  for set_name in $(chain_sets); do
    bash $yields/run.sh $DATASET $set_name
    bash $flow/run.sh $DATASET $set_name exp
    bash $eta/run.sh $DATASET $set_name
  done
  bash $eta/run.sh $DATASET variations
  bash $systematics/run.sh $DATASET
  bash $flow/run.sh $DATASET integrated
  bash $eta/run.sh $DATASET injected ;;
plots)
  bash $plots/run.sh $DATASET ;;
both)
  bash $plots/run.sh $DATASET both ;;
*)
  echo "stages: $stages"; exit 1 ;;
esac
