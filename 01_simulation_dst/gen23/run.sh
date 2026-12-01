#!/bin/bash
# Sim DSTs with the energy-dependent ECAL time resolution (libEmc of GEN23_DEFALL, hydra2-7.0, Debian 10 container).
#   bash run.sh <ag158ag|ag123ag> <production> [missing|all|test]
# <production>:<input list> from GEN23_PRODUCTIONS of the conf; one HGeant input "smash,delta" per line, one per job.
# Output: $SIM_OWN_DIR/<production>/root/<production>_<smash file>.root
# missing: only jobs without output (default); all: every job; test: one job, 500 events, output in root_test.
# Environment: NJOBS (first N inputs only), JOBPREFIX (job-name prefix).
usage="usage: bash run.sh <dataset> <production> [missing|all|test]"
[ $# -ge 2 ] || { echo "$usage"; exit 1; }

export DATASET=$1
production=$2
mode=${3:-missing}
step_dir=$(dirname $(readlink -f $0))
cd $step_dir
. ../../common/env.sh || exit 1
. ../../common/chain.sh

# input list of the production
inputs=""
for entry in $GEN23_PRODUCTIONS; do
  if [ "${entry%%:*}" = "$production" ]; then inputs=${entry#*:}; fi
done
[ -s "$inputs" ] || { echo "no input list for $production (GEN23_PRODUCTIONS)"; exit 1; }

dst_dir=$SIM_OWN_DIR/$production/root
events=100000
if [ $mode = test ]; then
  dst_dir=${dst_dir}_test
  events=500
fi
export SUBMISSIONBASE=$SUBMISSION_BASE/dst_$production

# one job per line, "delta,smash": the output is named after the last file
delta_first() {
  awk -F, '{ printf "%s", $2; for (i = 3; i <= NF; i++) printf ",%s", $i; printf ",%s\n", $1 }'
}
if [ -n "$DRY" ]; then
  echo "  submit $production ($mode): $SUBMISSIONBASE -> $dst_dir"
  wait_for_jobs ${JOBPREFIX}dst_$production
  exit 0
fi

# build analysisDST with the libEmc of GEN23_DEFALL
cp ../sim/analysisDST.cc .
apptainer exec -B /cvmfs,/lustre,/u $GEN23_SIF bash -c ". $GEN23_DEFALL > /dev/null 2>&1; make > build.log 2>&1"
[ -x analysisDST ] || { echo "build of analysisDST failed (build.log)"; exit 1; }

mkdir -p $dst_dir $SUBMISSIONBASE
job_list=$SUBMISSIONBASE/jobs_$mode.list
if [ $mode = test ]; then
  head -1 $inputs | delta_first > $job_list
elif [ $mode = missing ]; then
  head -${NJOBS:-1000000} $inputs | delta_first | skip_finished_jobs $dst_dir $production > $job_list
else
  head -${NJOBS:-1000000} $inputs | delta_first > $job_list
fi
if [ ! -s $job_list ]; then echo "===> nothing to submit"; exit 0; fi
echo "===> $production: $(wc -l < $job_list) jobs -> $dst_dir"

# submit, wait
export DEFALL=$GEN23_DEFALL OUTPUTDIR=$dst_dir FILENAME=$production PROGRAM=simDst.sh
export PAR5=$events PAR6="" PAR7=""
export RESOURCES="--mem=4000 --time=0-4:00:00 --partition main"
export JOBARRAYFILE=jobarray_dst_${DATASET}_$production.dat FILELIST=$job_list NFILESPERJOB=1
export SLURM_SINGULARITY_CONTAINER=$GEN23_SIF SBATCH_JOB_NAME=${JOBPREFIX}dst_$production
export SIM_REFID SIM_PARAM_FILE=$GEN23_PARAM_FILE NO_QA=1   # read by analysisDST
bash sendScript.sh | tail -1
wait_for_jobs ${JOBPREFIX}dst_$production
