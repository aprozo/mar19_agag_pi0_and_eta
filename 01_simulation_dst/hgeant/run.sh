#!/bin/bash
# HGeant of the injected thermal eta -> gamma gamma (Debian 10 container, hgeant2-7.0): submit, wait for the jobs.
#   bash run.sh <ag158ag|ag123ag> <first> <last> [missing|all|test]
# gen_eta.C (ETA_GEN_* of the data set) with the vertices of the transport HGeant file <n>, one job per file number.
# Settings: HGEANT_* of the data set. Output: $HGEANT_OUT/eta/<HGEANT_FILE>_<n>_1.root.
# missing: only jobs without output (default); all: every job; test: one job, 100 events, output in <dir>_test.
# Environment: NICE (sbatch --nice), OUTDIR (output dir), SUBMISSION_BASE (submission area), JOBPREFIX (job-name prefix).
usage="usage: bash run.sh <dataset> <first> <last> [missing|all|test]"
[ $# -ge 3 ] || { echo "$usage"; exit 1; }

# arguments and data set
export DATASET=$1
first_file=$2
last_file=$3
mode=${4:-missing}
step_dir=$(dirname $(readlink -f $0))
cd $step_dir
. ../../common/env.sh || exit 1
. ../../common/chain.sh

# job settings
output_dir=${OUTDIR:-$HGEANT_OUT/eta}
events=2000
if [ $mode = test ]; then
  output_dir=${output_dir}_test
  events=100
  last_file=$first_file
fi
export SUBMISSIONBASE=$SUBMISSION_BASE/hgeant_eta

if [ -n "$DRY" ]; then
  echo "  submit hgeant eta files $first_file-$last_file ($mode): $SUBMISSIONBASE -> $output_dir"
  wait_for_jobs ${JOBPREFIX}hgeant_eta
  exit 0
fi

# job list: one HGeant file number per job, as "<n>_1" (output <HGEANT_FILE>_<n>_1.root, as sendScript.sh names it)
mkdir -p $SUBMISSIONBASE
job_list=$SUBMISSIONBASE/jobs_$mode.list
for number in $(seq $first_file $last_file); do echo ${number}_1; done > $job_list.all
if [ $mode = missing ]; then
  skip_finished_jobs $output_dir $HGEANT_FILE < $job_list.all > $job_list
else
  mv $job_list.all $job_list
fi
if [ ! -s $job_list ]; then echo "===> nothing to submit"; exit 0; fi
echo "===> hgeant eta: $(wc -l < $job_list) jobs -> $output_dir"

# job settings read by hgeantJob.sh: ini template of this folder, inputs on lustre, eta generator
export HGEANT_GEOM HGEANT_VERTEX HGEANT_FILE
export HGEANT_INI_VERTEX=$(basename $HGEANT_INI_VERTEX)
export ETA_GEN_N ETA_GEN_T ETA_GEN_SIGMA_Y ETA_GEN_YCM MIDRAPIDITY

# submit, wait
export DEFALL=/cvmfs/hadessoft.gsi.de/install/debian10/6.24.02/hgeant2-7.0/defall.sh
export OUTPUTDIR=$output_dir FILENAME=$HGEANT_FILE PROGRAM=hgeantJob.sh PAR5=$events PAR6=$output_dir/work PAR7=
export RESOURCES="--mem=2000 --time=0-2:00:00 -p main --nice=${NICE:-0}"
export JOBARRAYFILE=jobarray_hgeant_${DATASET}_eta.dat FILELIST=$job_list NFILESPERJOB=1
export SLURM_SINGULARITY_CONTAINER=/cvmfs/vae.gsi.de/debian10/containers/user_container-production.sif
export SBATCH_JOB_NAME=${JOBPREFIX}hgeant_eta
bash sendScript.sh | tail -1
wait_for_jobs ${JOBPREFIX}hgeant_eta
