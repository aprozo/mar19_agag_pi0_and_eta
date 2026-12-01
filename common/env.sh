# X "<command>": run with ROOT/hydra (Debian 12 container + DEFALL unless already set up). sbatch only on the host.
#   . common/env.sh               (locations: common/paths.sh; with DATASET set also datasets/$DATASET.conf)
SIF=/cvmfs/vae.gsi.de/vae25/containers/user_container-production.sif   # Debian 12 container
DEFALL=/cvmfs/hadessoft.gsi.de/install/debian12/6.36.02/hydra2-7.6/defall.sh       # analysis
DEFALL_SIM=/cvmfs/hadessoft.gsi.de/install/debian12/6.36.02/hydra2-7.3/defall.sh   # sim DSTs (01_simulation_dst)
. $(dirname ${BASH_SOURCE[0]})/paths.sh || return 1
X() {
  if command -v root-config > /dev/null 2>&1; then bash -c "$1"
  else apptainer exec -B /cvmfs,/lustre,/u $SIF bash -c ". $DEFALL > /dev/null 2>&1; $1"; fi
}
