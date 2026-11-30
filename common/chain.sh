# Shared helpers of run_analysis.sh and the step run.sh files (sourced after common/env.sh with DATASET set).
# DRY=1: every helper prints its command instead of running it.

# ---- constants
# parameter keys of a set that act on the pure simulation: the set needs its own simulation histograms
SIM_CUT_KEYS="RPC_TIME_CUT|RPC_XY_CUT|ENERGY_CUT|BETA_CUT|CLUSTER_SIZE_CUT|ANGLE_CUT|SECTOR_|EMB_|CELL_|TRACK_ANGLE_MIN"
# event cuts: own data and embedding histograms, simulation of REF
EVENT_CUT_KEYS="EVT_FLAGS_EXTRA|NSTART_MAX"
# keys that need own histograms (otherwise a set reuses the REF histograms with other extraction settings)
OWN_HISTOGRAM_KEYS="$SIM_CUT_KEYS|$EVENT_CUT_KEYS|EFF_PER_SECTOR"
# photon-tree files per pair-histogram job: own sim, gen2.3 sim, embedding, data, injected eta
FILES_PER_JOB_SIM_OWN=170
FILES_PER_JOB_SIM_GEN23=25
FILES_PER_JOB_EMB=10
FILES_PER_JOB_DATA=20
FILES_PER_JOB_ETA=26
# batch resources of the pair-histogram jobs
SIM_RESOURCES="--mem=8000 --time=0-8:00:00 -p main"
DATA_RESOURCES="--mem=4000 --time=0-3:00:00 -p main"

# ---- running commands
# run <command line>: run it, or print it under DRY
run() {
  if [ -n "$DRY" ]; then echo "  $*"; else eval "$*"; fi
}
# in_container <command line>: run it with ROOT/hydra (X of common/env.sh), or print it under DRY
in_container() {
  if [ -n "$DRY" ]; then echo "  X: $1"; else X "$1"; fi
}
# run_macro <macro> <log> <argument>...: ROOT macro with ACLiC; text arguments are quoted, numbers passed as they are;
# MACRO_TIMEOUT (seconds): stop a macro that runs longer
run_macro() {
  local macro=$1 log=$2 arguments="" argument
  shift 2
  for argument in "$@"; do
    if [[ $argument =~ ^-?[0-9]+(\.[0-9]+)?$ ]]; then arguments+="${arguments:+,}$argument"
    else arguments+="${arguments:+,}\"$argument\""; fi
  done
  local timeout_prefix=""
  [ -n "$MACRO_TIMEOUT" ] && timeout_prefix="timeout $MACRO_TIMEOUT "
  in_container "${timeout_prefix}root -l -b -q '$macro+($arguments)' > $log 2>&1"
}
# show_log <log> <pattern>: print the matching lines of a macro log (not under DRY)
show_log() {
  if [ -z "$DRY" ]; then grep -h "$2" $1 | cut -c1-200; fi
}
# stage_banner <text>: time stamp and text
stage_banner() {
  echo "=== $(date '+%d %H:%M') $*"
}

# ---- batch jobs
# wait_for_jobs <job name>...: until no job with these names is queued or running
wait_for_jobs() {
  local job_name
  for job_name in "$@"; do
    if [ -n "$DRY" ]; then echo "  wait $job_name"; continue; fi
    sleep 60
    while squeue -u $USER -h -n $job_name | grep -q .; do sleep 60; done
  done
}
# merge_outputs <per-job dir> <merged file>: hadd of the job outputs; the per-job dir is removed (file quota)
merge_outputs() {
  in_container "hadd -f -k -j 8 $2 $1/*.root > /dev/null 2>&1 && [ -s $2 ] && rm -rf $1"
}
# in_background <command> <argument>...: run it in the background (serially under DRY, so the printed order is fixed)
in_background() {
  if [ -n "$DRY" ]; then "$@"; else "$@" & fi
}

# ---- parameter sets
# parameter_value <key>: value of a key in REF.conf + PARAMS of the data set
parameter_value() {
  { grep -v "^#" $R/parameters/REF.conf; echo "$PARAMS"; } |
    awk -v key=$1 '$1 == key { value = $2 } END { print value }'
}
# set_lines <set>: parameter lines of a set (PARAMS_<set> of the data set, else parameters/<set>.conf)
set_lines() {
  local override=PARAMS_$1
  if [ -n "${!override}" ]; then echo "${!override}"; else grep -v "^#" $R/parameters/$1.conf; fi
}
# set_has <set> <key regex>: true when the set changes one of these keys
set_has() {
  set_lines $1 | grep -qE "^($2)"
}
# set_needs_histograms <set>: true when the set needs its own pair histograms
set_needs_histograms() {
  set_has $1 "$OWN_HISTOGRAM_KEYS"
}
# histogram_set <set>: directory name of the histograms a set uses (its own or REF)
histogram_set() {
  if [ $1 != REF ] && set_needs_histograms $1; then echo $1; else echo REF; fi
}
# chain_sets: the variation sets of this data set (parameters/ minus SETS_SKIP)
chain_sets() {
  local set_name
  for set_name in $(ls $R/parameters | sed 's/.conf$//' | grep -v "^REF$"); do
    [[ " $SETS_SKIP " == *" $set_name "* ]] || echo $set_name
  done
}
# write_parameters <dir> <histogram set> [extra lines]: parameters.conf = REF.conf + PARAMS + paths + extra lines
#   (later keys win); the efficiency files come from the histogram set
write_parameters() {
  local dir=$1 histogram_dir=$ANA/$2 extra_lines=${3:-}
  if [ -n "$DRY" ]; then
    echo "  write $dir/parameters.conf (REF.conf + PARAMS + paths${extra_lines:+, $(echo $extra_lines)})"
    return
  fi
  mkdir -p $dir
  {
    grep -v "^#" $R/parameters/REF.conf
    echo "$PARAMS"
    echo "MIDRAPIDITY $MIDRAPIDITY"
    echo "PATH_TO_CORRECTION_DATA $CORR"
    echo "QUALITY_FILE $CORR/quality.txt"
    echo "EFF_RATIO_FILE $histogram_dir/photonEffRatio.root"
    echo "EP_EFF_FILE $histogram_dir/emb.root"
    echo "CHARGED_DIR $CHARGED_DIR"
    echo "QUALITY_MODE 1"
    echo -e "$extra_lines"
  } | grep -v "^$" > $dir/parameters.conf
}
# usage_if_missing <number of arguments> <needed> <usage text>: print the usage and stop when arguments are missing
usage_if_missing() {
  if [ $1 -lt $2 ]; then echo -e "$3"; exit 1; fi
}

export SYS_SETS="$(chain_sets | tr '\n' ' ')"   # sets of this chain (read by 07_systematics)

# ---- batch steps (01-03)
# build_program <program dir> <program> <environment script>: make in the container when a source is newer
#   (lock file: parallel steps build once)
build_program() {
  local dir=$1 program=$2 environment=$3 newer_sources
  newer_sources=$(find $dir $R/common -maxdepth 1 \( -name '*.C' -o -name '*.cc' -o -name '*.h' \) \
    -newer $dir/$program 2>/dev/null)
  if [ -x $dir/$program ] && [ -z "$newer_sources" ]; then return 0; fi
  echo "===> build $dir/$program"
  flock $dir/.build.lock apptainer exec -B /cvmfs,/lustre,/u $SIF \
    bash -c ". $environment > /dev/null 2>&1; make -s -C $dir 2>&1 | grep -i ' error'"
  [ -x $dir/$program ] || { echo "===> build of $program failed"; return 1; }
}
# write_tree_list <list> <dirs>: photon trees in <dir> or <dir>/out of all dirs, lepton trees excluded
write_tree_list() {
  local list=$1 pattern="" dir
  for dir in $2; do pattern+="$dir/*.root $dir/out/*.root "; done
  run "ls $pattern 2>/dev/null | grep -v _lep > $list.new && [ -s $list.new ] && mv $list.new $list"
}
# group_files_per_job <files per job>: comma separated file lists, one per job (stdin: one file per line)
group_files_per_job() {
  awk -v per_job=$1 '{ printf "%s%s", $0, (NR % per_job ? "," : "\n") } END { if (NR % per_job) print "" }'
}
# skip_finished_jobs <output dir> <output prefix>: drops the jobs whose output exists, named as sendScript.sh names it
#   (<prefix>_<last file of the job>.root); stdin: one job per line
skip_finished_jobs() {
  local job
  while read -r job; do
    if [ -s $1/$2_$(basename $job).root ]; then continue; fi
    echo $job
  done
}
