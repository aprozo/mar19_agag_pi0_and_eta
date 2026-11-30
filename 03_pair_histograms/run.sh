#!/bin/bash
# Same/mixed pair histograms (virgo host shell).
#   bash run.sh <ag158ag|ag123ag> set <SET>        histograms of a set (REF or parameters/<SET>.conf): simulation,
#                                                 embedding, photon-efficiency ratio, data
#   bash run.sh <ag158ag|ag123ag> eta              histograms of the injected eta sample (ETA_INJECTED)
#   bash run.sh <ag158ag|ag123ag> submit <tag> <analysis dir> <tree list> <files/job> <merged file> [mode] [emb]
#                                                 one batch production (mode missing (default)|all|test): submit, wait,
#                                                 second pass for failed jobs, merge
# Parameters: <analysis dir>/parameters.conf, frozen with a copy of its calibration dir; jobs write <analysis dir>/<tag>/.
# Outputs of a set: sim_<sample>.root per simulation sample, sim.root, sim_effref.root, emb.root, photonEffRatio.root, exp.root.
# Environment: RESOURCES (sbatch resources), SUBMISSION_BASE (other submission area), JOBPREFIX (job-name prefix).
usage="usage: bash run.sh <dataset> set <SET>
       bash run.sh <dataset> eta
       bash run.sh <dataset> submit <tag> <analysis dir> <tree list> <files/job> <merged file> [missing|all|test] [emb]"
[ $# -ge 2 ] || { echo "$usage"; exit 1; }

# ---- arguments and data set
export DATASET=$1
command=$2
shift 2
step_dir=$(dirname $(readlink -f $0))
cd $step_dir
. ../common/env.sh || exit 1
. ../common/chain.sh

# submit_production <tag> <analysis dir> <tree list> <files/job> <mode> <emb>: one sendScript.sh submission (no waiting)
submit_production() {
  local tag=$1 analysis_dir=$2 tree_list=$3 files_per_job=$4 mode=$5 embedding=$6
  local output_dir=$analysis_dir/$tag
  if [ $mode = test ]; then output_dir=${output_dir}_test; files_per_job=1; fi
  if [ -n "$DRY" ]; then
    echo "  submit $tag ($mode, $files_per_job files per job): $tree_list -> $output_dir"
    return
  fi
  if [ ! -f $analysis_dir/parameters.conf ]; then echo "===> no $analysis_dir/parameters.conf"; return 1; fi
  if [ ! -s $tree_list ]; then echo "===> no input list $tree_list"; return 1; fi
  if [ $mode = all ]; then rm -rf $output_dir; fi
  export SUBMISSIONBASE=$SUBMISSION_BASE/$tag
  # parameters and calibration dir frozen for these jobs
  mkdir -p $SUBMISSIONBASE
  local conf=$SUBMISSIONBASE/parameters.conf
  cp $analysis_dir/parameters.conf $conf
  local corr=$(awk '/^PATH_TO_CORRECTION_DATA/{print $2}' $conf | tail -1)
  if [ -d "$corr" ]; then
    rm -rf $SUBMISSIONBASE/corr
    cp -r $corr $SUBMISSIONBASE/corr
    sed -i "s#^PATH_TO_CORRECTION_DATA.*#PATH_TO_CORRECTION_DATA $SUBMISSIONBASE/corr#" $conf
  fi
  # job list: one comma separated tree list per job
  local job_list=$SUBMISSIONBASE/jobs_$mode.list
  if [ $mode = test ]; then
    head -1 $tree_list > $job_list
  elif [ $mode = missing ]; then
    group_files_per_job $files_per_job < $tree_list | skip_finished_jobs $output_dir $tag > $job_list
  else
    group_files_per_job $files_per_job < $tree_list > $job_list
  fi
  if [ ! -s $job_list ]; then echo "===> $tag: nothing to submit"; return; fi
  echo "===> $tag: $(wc -l < $job_list) jobs -> $output_dir"
  export OUTPUTDIR=$output_dir FILENAME=$tag PROGRAM=photons_to_histograms PAR5=$conf PAR6=$embedding PAR7=
  local resources=${RESOURCES:-$DATA_RESOURCES}
  export JOBARRAYFILE=jobarray_${DATASET}_$tag.dat FILELIST=$job_list NFILESPERJOB=1
  export SLURM_SINGULARITY_CONTAINER=$SIF SBATCH_JOB_NAME=${JOBPREFIX}$tag
  RESOURCES="$resources" bash sendScript.sh | tail -1
}
# production <tag> <analysis dir> <tree list> <files/job> <merged file> [mode] [emb]: submit, wait, resubmit failed jobs
#   once, wait, merge the job outputs into <merged file>
production() {
  local tag=$1 analysis_dir=$2 tree_list=$3 files_per_job=$4 merged_file=$5 mode=${6:-missing} embedding=${7:-}
  if [ -z "$DRY" ]; then
    build_program $step_dir photons_to_histograms $step_dir/defall.sh || return 1
  fi
  submit_production $tag $analysis_dir $tree_list $files_per_job $mode "$embedding" || return 1
  wait_for_jobs ${JOBPREFIX}$tag
  if [ $mode = test ]; then return 0; fi
  submit_production $tag $analysis_dir $tree_list $files_per_job missing "$embedding" || return 1
  wait_for_jobs ${JOBPREFIX}$tag
  merge_outputs $analysis_dir/$tag $merged_file
}
# sim_files_per_job <sample>: tree files per job of a simulation sample
sim_files_per_job() {
  if [ $1 = gen23 ]; then echo $FILES_PER_JOB_SIM_GEN23; else echo $FILES_PER_JOB_SIM_OWN; fi
}
# sim_tree_list <sample>: photon-tree list of a simulation sample
sim_tree_list() {
  if [ $1 = gen23 ]; then echo $LIST_SIM_GEN23; else echo $LIST_SIM; fi
}
# simulation_histograms <set dir> <set> <samples>: one production per sample (sim_<sample>.root), then sim.root of all samples
simulation_histograms() {
  local set_dir=$1 set_name=$2 samples=$3 sample merged_files=""
  for sample in $samples; do
    RESOURCES="$SIM_RESOURCES" in_background production sim_${sample}_$set_name $set_dir $(sim_tree_list $sample) \
      $(sim_files_per_job $sample) $set_dir/sim_$sample.root all
    merged_files+="$set_dir/sim_$sample.root "
  done
  wait_background || return 1
  in_container "hadd -f $set_dir/sim.root $merged_files > /dev/null 2>&1"
}
# efficiency_reference <set dir> <set> <samples>: simulation with the dead-cell masks of the embedding day (EMB_DAY)
efficiency_reference() {
  local set_dir=$1 set_name=$2 samples=$3 sample merged_files=""
  local embedding_day=$(efficiency_reference_day)
  run "mkdir -p $set_dir/effref"
  local reference_conf=$set_dir/effref/parameters.conf
  run "{ grep -v '^QUALITY_DAY' $set_dir/parameters.conf; echo 'QUALITY_DAY $embedding_day'; } > $reference_conf"
  for sample in $samples; do
    RESOURCES="$SIM_RESOURCES" in_background production sim_${sample}_effref_$set_name $set_dir/effref \
      $(sim_tree_list $sample) \
      $(sim_files_per_job $sample) $set_dir/effref/sim_${sample}_effref_$set_name.root all
    merged_files+="$set_dir/effref/sim_${sample}_effref_$set_name.root "
  done
  wait_background || return 1
  in_container "hadd -f $set_dir/sim_effref.root $merged_files > /dev/null 2>&1"
}
# set_histograms <SET>: simulation (by the cuts of the set), embedding -> photon-efficiency ratio -> data
set_histograms() {
  local set_name=$1 set_dir=$ANA/$1 samples=$SIM_SAMPLES
  local tag=$(echo $set_name | sed 's/^REF$/ref/')
  if [ $set_name = REF ]; then
    write_parameters $set_dir REF
  else
    write_parameters $set_dir $set_name "$(set_lines $set_name)"
  fi
  in_background production emb_$tag $set_dir $LIST_EMB $FILES_PER_JOB_EMB $set_dir/emb.root all emb
  if [ $set_name != REF ] && set_has $set_name "$EVENT_CUT_KEYS" && ! set_has $set_name "$SIM_CUT_KEYS"; then
    # event cuts: simulation of REF
    local file
    for file in sim.root sim_effref.root $(for sample in $SIM_SAMPLES; do echo sim_$sample.root; done); do
      run "ln -sf $ANA/REF/$file $set_dir/$file"
    done
  else
    # track-angle veto: only the sample with track angles (TRACK_ANGLE_SIM), if one is named
    if [ $set_name != REF ] && set_has $set_name TRACK_ANGLE_MIN && [ -n "$TRACK_ANGLE_SIM" ]; then samples=$TRACK_ANGLE_SIM; fi
    in_background simulation_histograms $set_dir $tag "$samples"
    in_background efficiency_reference $set_dir $tag "$samples"
  fi
  wait_background || return 1
  MACRO_OUTPUT=$set_dir/photonEffRatio.root run_macro $step_dir/effRatio.C $set_dir/effRatio.log $set_dir/emb.root \
    $set_dir/sim_effref.root $set_dir/photonEffRatio.root || return 1
  production data_$tag $set_dir $LIST_EXP $FILES_PER_JOB_DATA $set_dir/exp.root missing
}

case $command in
  set)
    [ $# -ge 1 ] || { echo "$usage"; exit 1; }
    set_histograms $1 || exit 1 ;;
  eta)
    write_parameters $ANA/simeta REF
    RESOURCES="$SIM_RESOURCES" production sim_eta $ANA/simeta $LIST_SIM_ETA $FILES_PER_JOB_ETA $ANA/simeta/sim.root all || exit 1 ;;
  submit)
    [ $# -ge 5 ] || { echo "$usage"; exit 1; }
    production "$@" || exit 1 ;;
  *)
    echo "$usage"; exit 1 ;;
esac
