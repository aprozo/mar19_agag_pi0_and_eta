#!/bin/bash
# Own simulation with the data ECAL cluster settings (virgo host shell): DSTs -> photon trees in the same job.
#   bash run.sh <ag158ag|ag123ag> <production> [missing|all|test]     submit, wait for the jobs
#   bash run.sh <ag158ag|ag123ag> lists                               tree lists of the sim and injected-eta productions
# <production>: name from SIM_PRODUCTIONS / ETA_PRODUCTIONS of the data set, or any name with INPUTS given.
# Inputs: INPUTS (one merged HGeant input "smash,delta" per line); default: first NJOBS (200) lines of the official job array.
# Output: <tree dir>/<production>_<n>.root, tree dir SIM_TREE_OUTPUT_DIR of the conf or $SIM_OWN_DIR/<production>/trees;
# KEEP_DST=1 (default): DSTs kept in $SIM_OWN_DIR/<production>/root.
# missing: only jobs without output (default); all: every job; test: one job, 500 events, outputs in <dir>_test.
# hydra2-7.3 (sim/defall.sh): the tree program is built for it as exp_sim_to_photons_hydra73 (02_photon_trees/build_hydra73).
# Environment: NPER (inputs per job, default 1), NEVENTS (events per input, default 100000), NJOBS, TREEDIR (other tree dir),
#   SUBMISSION_BASE (submission area), JOBPREFIX (job-name prefix).
usage="usage: bash run.sh <dataset> <production> [missing|all|test]\n       bash run.sh <dataset> lists"
[ $# -ge 2 ] || { echo -e "$usage"; exit 1; }

# ---- arguments and data set
export DATASET=$1
production=$2
mode=${3:-missing}
step_dir=$(dirname $(readlink -f $0))
cd $step_dir
. ../common/env.sh || exit 1
. ../common/chain.sh

if [ $production = lists ]; then
  write_tree_list $LIST_SIM "$SIM_TREE_DIRS"
  if [ "$ETA_INJECTED" = 1 ]; then write_tree_list $LIST_SIM_ETA "$ETA_TREE_DIRS"; fi
  exit 0
fi

# ---- job settings
production_tree_dir=${SIM_TREE_OUTPUT_DIR:-$SIM_OWN_DIR/$production/trees}
tree_dir=${TREEDIR:-$production_tree_dir}
dst_dir=$SIM_OWN_DIR/$production/root
if [ "${KEEP_DST:-1}" != 1 ]; then dst_dir=-; fi
inputs_per_job=${NPER:-1}
events=${NEVENTS:-100000}
if [ $mode = test ]; then
  tree_dir=${tree_dir}_test
  if [ $dst_dir != - ]; then dst_dir=${dst_dir}_test; fi
  events=500
  inputs_per_job=1
fi
export SUBMISSIONBASE=$SUBMISSION_BASE/dst_$production
job_dir=$SUBMISSIONBASE/jobs_$mode   # one input file per job

# hgeant_inputs: one merged HGeant input per line
hgeant_inputs() {
  if [ -n "$INPUTS" ]; then cat $INPUTS
  else head -${NJOBS:-200} $SIM_JOBS | awk '{print $3}' | tr '#' ','; fi
}
# group_inputs_per_job: writes <job dir>/<n> with inputs_per_job inputs each, prints the file names
group_inputs_per_job() {
  awk -v per_job=$inputs_per_job -v dir=$job_dir '
    { job = int((NR - 1) / per_job) + 1
      file = dir "/" job
      if (job != previous) { if (previous) close(previous_file); print file; previous = job; previous_file = file }
      print > file }'
}
if [ -n "$DRY" ]; then
  echo "  submit $production ($mode, ${inputs_per_job} inputs per job): $SUBMISSIONBASE -> $tree_dir, DSTs $dst_dir"
  wait_for_jobs ${JOBPREFIX}dst_$production
  exit 0
fi

# ---- build: analysisDST and the tree program, both with hydra2-7.3
tree_program=exp_sim_to_photons_hydra73
build_program $step_dir/sim analysisDST $step_dir/defall.sh || exit 1
build_program $R/02_photon_trees $tree_program $step_dir/defall.sh "APP_NAME=$tree_program BUILD_DIR=./build_hydra73" || exit 1

# ---- inputs on lustre: tree program, its calibration start and parameters (read as ../parameters.conf)
mkdir -p $SUBMISSIONBASE/corr $job_dir
[ $dst_dir = - ] || mkdir -p $dst_dir
rsync -a --exclude 'build*' --exclude lists ../02_photon_trees $SUBMISSIONBASE/
rsync -a $R/inputs/trees/ $SUBMISSIONBASE/corr/
write_tree_parameters $SUBMISSIONBASE/parameters.conf $SUBMISSIONBASE/corr

# ---- job list: one input file per job (output <production>_<n>.root, as sendScript.sh names it)
job_list=$SUBMISSIONBASE/jobs_$mode.list
rm -f $job_dir/*
if [ $mode = test ]; then
  hgeant_inputs | head -1 | group_inputs_per_job > $job_list
elif [ $mode = missing ]; then
  hgeant_inputs | group_inputs_per_job | skip_finished_jobs $tree_dir $production > $job_list
else
  hgeant_inputs | group_inputs_per_job > $job_list
fi
if [ ! -s $job_list ]; then echo "===> nothing to submit"; exit 0; fi
echo "===> $production: $(wc -l < $job_list) jobs -> $tree_dir (DSTs: $dst_dir)"

# ---- submit (sendScript.sh: HADES template), wait
export OUTPUTDIR=$tree_dir FILENAME=$production PROGRAM=simDstToTree.sh
export PAR5=$events PAR6=$SUBMISSIONBASE/02_photon_trees/$tree_program PAR7=$dst_dir
export RESOURCES="--mem=4000 --time=0-8:00:00 --partition main"
export JOBARRAYFILE=jobarray_dst_${DATASET}_$production.dat FILELIST=$job_list NFILESPERJOB=1
export SLURM_SINGULARITY_CONTAINER=$SIF SBATCH_JOB_NAME=${JOBPREFIX}dst_$production
export SIM_REFID SIM_PARAM_FILE NO_QA=1   # read by analysisDST
bash sendScript.sh | tail -1
wait_for_jobs ${JOBPREFIX}dst_$production
