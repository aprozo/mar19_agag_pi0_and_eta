#!/bin/bash
# eta -> gamma gamma.
#   bash run.sh <ag158ag|ag123ag> <REF|SET|sim_<sample>>   eta.C of a set with its own histograms
#   bash run.sh <ag158ag|ag123ag> flow                    etaFlow.C of REF (eta and pi0 v1, v2, invariant-mass method)
#   bash run.sh <ag158ag|ag123ag> variations              extraction variations of REF (fit order and range, photon
#                                                         threshold, rapidity range): $ANA/REF/eta_<FIT|THR|YR>_<n>.root
#   bash run.sh <ag158ag|ag123ag> injected                yield with the injected eta sample (ETA_INJECTED; etaInjected.C)
usage="usage: bash run.sh <dataset> <REF|SET|sim_<sample>|flow|variations|injected>"
[ $# -ge 2 ] || { echo "$usage"; exit 1; }

export DATASET=$1
what=$2
step_dir=$(dirname $(readlink -f $0))
. $step_dir/../common/env.sh || exit 1
. $R/common/chain.sh
eta_timeout=1800   # seconds, eta.C fits
reference=$ANA/REF

case $what in
  flow)
    MACRO_OUTPUT=$reference/etaFlow.root run_macro $step_dir/etaFlow.C $reference/etaFlow.log $reference/exp.root \
      $reference/sim.root $reference/eta.root $reference || exit 1 ;;
  variations)
    # <polynomial order> <fit range low> <high> <photon threshold bin> <tag> [first last rapidity bin]
    while read -r order fit_low fit_high threshold tag first_y last_y; do
      MACRO_TIMEOUT=$eta_timeout MACRO_OUTPUT=$reference/eta$tag.root run_macro $step_dir/eta.C $reference/eta$tag.log \
        $reference/exp.root $reference/sim.root $reference \
        $order $fit_low $fit_high $threshold $tag 0 ${first_y:-1} ${last_y:-5} || exit 1
    done <<'VARIATIONS'
2 340 860 0 _FIT_1
4 340 860 0 _FIT_2
3 300 900 0 _FIT_3
4 300 900 0 _FIT_4
3 380 800 0 _FIT_5
2 380 800 0 _FIT_6
3 420 760 0 _FIT_7
2 420 760 0 _FIT_8
3 340 860 2 _THR_1
3 340 860 4 _THR_2
3 340 860 5 _THR_3
3 340 860 0 _YR_1 1 3
3 340 860 0 _YR_2 2 5
VARIATIONS
    ;;
  injected)
    if [ "$ETA_INJECTED" != 1 ]; then echo "no injected eta sample for $DATASET (ETA_INJECTED)"; exit 0; fi
    read beta_correction beta_correction_error <<< "$ETA_BETA_CORR"
    MACRO_OUTPUT=$ANA/eta_injected/etaResult.txt run_macro $step_dir/etaInjected.C $ANA/eta_injected.log $ANA \
      $ANA/simeta/sim.root $ANA/eta_injected $beta_correction $beta_correction_error $ETA_PT_MAX || exit 1
    show_log $ANA/eta_injected/etaResult.txt "RESULT" ;;
  sim_*)
    MACRO_TIMEOUT=$eta_timeout MACRO_OUTPUT=$ANA/$what/eta.root run_macro $step_dir/eta.C $ANA/$what/eta.log \
      $reference/exp.root $reference/sim_${what#sim_}.root $ANA/$what || exit 1 ;;
  *)
    if [ $what != REF ] && ! set_needs_histograms $what; then echo "$what: no own histograms, eta of REF"; exit 0; fi
    MACRO_TIMEOUT=$eta_timeout MACRO_OUTPUT=$ANA/$what/eta.root run_macro $step_dir/eta.C $ANA/$what/eta.log \
      $ANA/$what/exp.root $ANA/$what/sim.root $ANA/$what || exit 1
    if [ $what = REF ]; then show_log $reference/eta.log "^0-30%  \|eta/pi0\|peak"; fi ;;
esac
