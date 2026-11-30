#!/bin/bash
# HGeant productions (virgo host shell, Debian 10 container, hgeant2-7.0): submit, wait for the jobs.
#   bash run.sh <ag158ag|ag123ag> <eta|urqmd> <first> <last> [missing|all|test]
# eta: thermal eta -> gamma gamma (gen_eta.C, NETA/TETA/SIGY) with the vertices of the transport HGeant file <n>;
# urqmd: UrQMD evt file <n>. Settings: HGEANT_* of the data set. Output: $HGEANT_OUT/<type>/<HGEANT_FILE>_<n>_1.root.
# Environment: NICE (sbatch --nice), OUTDIR (output dir), SUBBASE (submission area), JOBPREFIX (job-name prefix).
usage="usage: bash run.sh <dataset> <eta|urqmd> <first> <last> [missing|all|test]"
[ $# -ge 4 ] || { echo "$usage"; exit 1; }

# ---- arguments and data set
export DATASET=$1
type=$2
first_file=$3
last_file=$4
mode=${5:-missing}
step_dir=$(dirname $(readlink -f $0))
cd $step_dir
. ../../common/env.sh || exit 1
. ../../common/chain.sh

# ---- job settings
output_dir=${OUTDIR:-$HGEANT_OUT/$type}
events=2000
if [ $mode = test ]; then
  output_dir=${output_dir}_test
  events=100
  last_file=$first_file
fi
export SUBMISSIONBASE=$SUBBASE/hgeant_$type

if [ -n "$DRY" ]; then
  echo "  submit hgeant $type files $first_file-$last_file ($mode): $SUBMISSIONBASE -> $output_dir"
  wait_for_jobs ${JOBPREFIX}hgeant_$type
  exit 0
fi

# ---- job list: one HGeant file number per job, as "<n>_1" (output <HGEANT_FILE>_<n>_1.root, as sendScript.sh names it)
mkdir -p $SUBMISSIONBASE
job_list=$SUBMISSIONBASE/jobs_$mode.list
for number in $(seq $first_file $last_file); do echo ${number}_1; done > $job_list.all
if [ $mode = missing ]; then
  skip_finished_jobs $output_dir $HGEANT_FILE < $job_list.all > $job_list
else
  mv $job_list.all $job_list
fi
if [ ! -s $job_list ]; then echo "===> nothing to submit"; exit 0; fi
echo "===> hgeant $type: $(wc -l < $job_list) jobs -> $output_dir"

# ---- job settings read by hgeantJob.sh: ini templates of this folder, inputs on lustre
export HGEANT_GEOM HGEANT_VERTEX HGEANT_EVT HGEANT_FILE MIDRAPIDITY
export HGEANT_INI=$(basename $HGEANT_INI) HGEANT_INI_VERTEX=$(basename $HGEANT_INI_VERTEX)

# ---- submit (sendScript.sh: HADES template), wait
export OUTPUTDIR=$output_dir FILENAME=$HGEANT_FILE PROGRAM=hgeantJob.sh PAR5=$events PAR6=$type PAR7=$output_dir/work
export RESOURCES="--mem=2000 --time=0-2:00:00 -p main --nice=${NICE:-0}"
export JOBARRAYFILE=jobarray_hgeant_${DATASET}_$type.dat FILELIST=$job_list NFILESPERJOB=1
export SLURM_SINGULARITY_CONTAINER=/cvmfs/vae.gsi.de/debian10/containers/user_container-production.sif
export SBATCH_JOB_NAME=${JOBPREFIX}hgeant_$type
bash sendScript.sh | tail -1
wait_for_jobs ${JOBPREFIX}hgeant_$type
