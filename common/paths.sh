# Locations: DATASET=ag158ag|ag123ag selects datasets/$DATASET.conf (sourced by run_analysis.sh and the sendScripts).
R=$(cd $(dirname ${BASH_SOURCE[0]})/.. && pwd)                          # repository
SIF=/cvmfs/vae.gsi.de/vae25/containers/user_container-production.sif    # Debian 12 container
MODEL_DIR=/lustre/hades/user/$(whoami)/flow_models                       # transport-model flow histograms, both energies (inputs/models/make)
[ -f $R/datasets/${DATASET:-none}.conf ] || { echo "paths.sh: DATASET must be one of: $(ls $R/datasets | sed 's/.conf$//' | tr '\n' ' ')" >&2; return 1 2> /dev/null || exit 1; }
. $R/datasets/$DATASET.conf
export DATASET MIDRAPIDITY APART LABEL EBEAM SIM_LABEL                             # read by 06_eta, 08_plots
LIST_EXP=$LISTS/trees_exp.list; LIST_SIM=$LISTS/trees_sim.list; LIST_EMB=$LISTS/trees_emb.list
LIST_SIM_MG=$LISTS/trees_sim_mg.list; LIST_SIM_ETA=$LISTS/trees_sim_eta.list
RESULTS_BOTH=$HOME/scratch/pi0/results/both                              # plots of both energies (run_analysis.sh both)
export UNIGEN=$HOME/scratch/pi0/work/flow_models/unigen                  # UniGen classes for inputs/models/make
