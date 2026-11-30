# Locations, sourced by common/env.sh. With DATASET=ag158ag|ag123ag also those of datasets/$DATASET.conf.
R=$(cd $(dirname ${BASH_SOURCE[0]})/.. && pwd)                         # repository
LUSTRE_USER=${LUSTRE_USER:-prozorov}                                    # owner of the lustre areas of the confs (inputs and outputs)
RESULTS_BASE=${RESULTS_BASE:-$HOME/scratch/pi0}                         # plots and tables; RESULTS of a conf lies below it
RESULTS_BOTH=$RESULTS_BASE/results/both                                 # plots of both energies (run_analysis.sh both)
MODEL_DIR=$R/inputs/models                                              # transport-model flow, both energies (made by inputs/models/make)
export UNIGEN=${UNIGEN:-$HOME/scratch/pi0/work/flow_models/unigen}      # UniGen classes, only for inputs/models/make
if [ -z "$DATASET" ]; then return 0 2> /dev/null || exit 0; fi

[ -f $R/datasets/$DATASET.conf ] || { echo "paths.sh: DATASET must be one of: $(ls $R/datasets | sed 's/.conf$//' | tr '\n' ' ')" >&2; return 1 2> /dev/null || exit 1; }
. $R/datasets/$DATASET.conf
export DATASET MIDRAPIDITY NPART_GLAUBER NPART_GLAUBER_ERR LABEL EBEAM SIM_LABEL ETA_GEN_T ETA_GEN_SIGMA_Y   # read by 06_eta, 08_plots, GlobalParameters.h (fallback)
LIST_EXP=$LISTS/trees_exp.list
LIST_SIM=$LISTS/trees_sim.list
LIST_EMB=$LISTS/trees_emb.list
LIST_SIM_GEN23=$LISTS/trees_sim_mg.list
LIST_SIM_ETA=$LISTS/trees_sim_eta.list
