# X "<command>": run with ROOT/hydra (Debian 12 container + common/defall.sh unless already set up). sbatch only on the host.
#   . common/env.sh               (locations: common/paths.sh; DATASET=ag158ag|ag123ag set: also those of datasets/$DATASET.conf)
SIF=/cvmfs/vae.gsi.de/vae25/containers/user_container-production.sif   # Debian 12 container
. $(dirname ${BASH_SOURCE[0]})/paths.sh || return 1
X() {
  if command -v root-config > /dev/null 2>&1; then bash -c "$1"
  else apptainer exec -B /cvmfs,/lustre,/u $SIF bash -c ". $R/common/defall.sh > /dev/null 2>&1; $1"; fi
}
