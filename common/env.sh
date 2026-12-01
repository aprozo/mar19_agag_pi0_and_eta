# Hydra versions and locations; run on vae25 (Debian 12, sbatch).
#   . common/env.sh               (locations: common/paths.sh; with DATASET set also datasets/$DATASET.conf)
DEFALL=/cvmfs/hadessoft.gsi.de/install/debian12/6.36.02/hydra2-7.6/defall.sh       # analysis
DEFALL_SIM=/cvmfs/hadessoft.gsi.de/install/debian12/6.36.02/hydra2-7.3/defall.sh   # sim DSTs (01_simulation_dst)
. $(dirname ${BASH_SOURCE[0]})/paths.sh || return 1
