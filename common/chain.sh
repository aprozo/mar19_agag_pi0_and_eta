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
# run_macro <macro> <log> <argument>...: ROOT macro with ACLiC; text arguments are quoted, numbers passed as they are.
#   Fails on a non-zero exit code, a compilation error in the log, or a missing MACRO_OUTPUT (file) afterwards.
#   MACRO_TIMEOUT (seconds): stop a macro that runs longer
run_macro() {
  local macro=$1 log=$2 arguments="" argument
  shift 2
  for argument in "$@"; do
    if [[ $argument =~ ^-?[0-9]+(\.[0-9]+)?$ ]]; then arguments+="${arguments:+,}$argument"
    else arguments+="${arguments:+,}\"$argument\""; fi
  done
  local timeout_prefix=""
  if [ -n "$MACRO_TIMEOUT" ]; then timeout_prefix="timeout $MACRO_TIMEOUT "; fi
  in_container "${timeout_prefix}root -l -b -q '$macro+($arguments)' > $log 2>&1"
  local status=$?
  if [ -n "$DRY" ]; then return 0; fi
  if [ $status -ne 0 ] || grep -q "Error in <ACLiC>\|ld returned" $log; then
    echo "===> $(basename $macro) failed (exit code $status), log $log"
    return 1
  fi
  if [ -n "$MACRO_OUTPUT" ] && [ ! -s "$MACRO_OUTPUT" ]; then
    echo "===> $(basename $macro): no output $MACRO_OUTPUT, log $log"
    return 1
  fi
}
# show_log <log> <pattern>: print the matching lines of a macro log (not under DRY)
show_log() {
  if [ -z "$DRY" ]; then grep -h "$2" $1 | cut -c1-200; fi
}
# stage_banner <text>: time stamp and text
stage_banner() {
  echo "=== $(date '+%d %H:%M') $*"
}

# ---- background commands
BACKGROUND_PIDS=()
BACKGROUND_FAILED=0
# in_background <command> <argument>...: run it in the background, collected by wait_background (serially under DRY,
#   so that the printed order is fixed)
in_background() {
  if [ -n "$DRY" ]; then
    "$@" || BACKGROUND_FAILED=1
    return 0
  fi
  ( BACKGROUND_PIDS=(); BACKGROUND_FAILED=0; "$@" ) &
  BACKGROUND_PIDS+=($!)
}
# wait_background: wait for the commands started by in_background; false when one of them failed
wait_background() {
  local pid status=$BACKGROUND_FAILED
  for pid in "${BACKGROUND_PIDS[@]}"; do
    wait $pid || status=1
  done
  BACKGROUND_PIDS=()
  BACKGROUND_FAILED=0
  return $status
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

# ---- parameter sets
# conf_lines <file>...: "KEY value" lines of conf files or text on stdin, without comments and empty lines
conf_lines() {
  sed -e 's/[[:space:]]*#.*$//' -e '/^[[:space:]]*$/d' "$@"
}
# set_lines <set>: parameter lines of a set (PARAMS_<set> of the data set, else parameters/<set>.conf)
set_lines() {
  local override=PARAMS_$1
  if [ -n "${!override}" ]; then echo "${!override}" | conf_lines; else conf_lines $R/parameters/$1.conf; fi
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
# analysis_lines: REF.conf + PARAMS of the data set (later keys win)
analysis_lines() {
  conf_lines $R/parameters/REF.conf
  echo "$PARAMS" | conf_lines
  echo "MIDRAPIDITY $MIDRAPIDITY"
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
    analysis_lines
    echo "PATH_TO_CORRECTION_DATA $CORR"
    echo "QUALITY_FILE $CORR/quality.txt"
    echo "EFF_RATIO_FILE $histogram_dir/photonEffRatio.root"
    echo "EP_EFF_FILE $histogram_dir/emb.root"
    echo -e "$extra_lines"
  } | grep -v "^$" > $dir/parameters.conf
}
# write_tree_parameters <file> <calibration dir>: parameters.conf of the tree step (read by the jobs as ../parameters.conf)
write_tree_parameters() {
  {
    analysis_lines
    echo "PATH_TO_CORRECTION_DATA $2"
    echo "PATH_TO_SECTOR_LIST $SECTOR_LIST"
    echo "CENTRALITY_FILE $CENT_FILE"
  } > $1
}
# efficiency_reference_day: beam-time day of the efficiency reference (the embedding day, EMB_DAY of the conf)
efficiency_reference_day() {
  echo $((10#$EMB_DAY))
}
# usage_if_missing <number of arguments> <needed> <usage text>: print the usage and stop when arguments are missing
usage_if_missing() {
  if [ $1 -lt $2 ]; then echo -e "$3"; exit 1; fi
}

export SYS_SETS="$(chain_sets | tr '\n' ' ')"   # sets of this chain (read by 05_pi0_flow/flowSys.C and 07_systematics)

# ---- batch steps (01-03)
# program_is_stale <program dir> <program>: true when the program is missing or a source is newer
program_is_stale() {
  local dir=$1 program=$2
  if [ ! -x $dir/$program ]; then return 0; fi
  [ -n "$(find $dir $R/common -maxdepth 1 \( -name '*.C' -o -name '*.cc' -o -name '*.h' \) -newer $dir/$program 2> /dev/null)" ]
}
# build_program <program dir> <program> <environment script> [make arguments]: make in the container when the program is
#   stale (lock file: parallel steps build once); fails when make fails or leaves a stale program
build_program() {
  local dir=$1 program=$2 environment=$3 make_arguments=${4:-}
  local log=$dir/.build_$program.log
  (
    flock 9
    if ! program_is_stale $dir $program; then exit 0; fi
    echo "===> build $dir/$program"
    apptainer exec -B /cvmfs,/lustre,/u $SIF bash -c ". $environment > /dev/null 2>&1; make -s -C $dir $make_arguments" > $log 2>&1
  ) 9> $dir/.build.lock
  local status=$?
  if [ $status -ne 0 ] || program_is_stale $dir $program; then
    grep -i "error" $log 2> /dev/null | head -20
    echo "===> build of $program failed (log $log)"
    return 1
  fi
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
