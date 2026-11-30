#!/bin/bash
# Photon (+ lepton) trees from DSTs (virgo host shell): submit, wait for the jobs, write the tree list.
#   bash run.sh <ag158ag|ag123ag> <exp|emb|gen23> [missing|all|test]
# exp: data; emb: pi0 embedding; gen23: gen2.3 sim (own sim trees: 01_simulation_dst).
# missing: only jobs without output (default); all: every job; test: one file, 500 events, output in <dir>_test.
# Output: <tree dir>/<prefix>_<last DST of the job>.root (prefix exp, emb, mg); tree list.
# Environment: OUTDIR (other output dir), SUBMISSION_BASE (other submission area), JOBPREFIX (job-name prefix).
usage="usage: bash run.sh <dataset> <exp|emb|gen23> [missing|all|test]"
[ $# -ge 2 ] || { echo "$usage"; exit 1; }

# ---- arguments and data set
export DATASET=$1
sample=$2
mode=${3:-missing}
step_dir=$(dirname $(readlink -f $0))
cd $step_dir
. ../common/env.sh || exit 1
. ../common/chain.sh

# ---- sample settings: tree mode (1 data, 0 sim/embedding), files per job, output dir and file prefix, tree list
#   (gen2.3: prefix mg of the existing trees)
case $sample in
  exp)   tree_mode=1; files_per_job=25; tree_dir=$PHOTONS_EXP;     prefix=exp; tree_list=$LIST_EXP ;;
  emb)   tree_mode=0; files_per_job=25; tree_dir=$TREES_EMB;       prefix=emb; tree_list=$LIST_EMB ;;
  gen23) tree_mode=0; files_per_job=50; tree_dir=$TREES_SIM_GEN23; prefix=mg;  tree_list=$LIST_SIM_GEN23 ;;
  *) echo "$usage"; exit 1 ;;
esac
tree_dir=${OUTDIR:-$tree_dir}
events=-1
if [ $mode = test ]; then
  tree_dir=${tree_dir}_test
  events=500
  files_per_job=1
fi
export SUBMISSIONBASE=$SUBMISSION_BASE/trees_$prefix

# dst_files: DSTs of the sample, one per line
dst_files() {
  local day
  case $sample in
    exp) for day in $DAYS; do ls $DST_EXP/$day/root | grep accepted.root | sed "s#^#$DST_EXP/$day/root/#"; done ;;
    emb) ls $DST_EMB | grep "root$" | sed "s#^#$DST_EMB/#" ;;
    gen23) sed 's#^/lustre/nyx/#/lustre/#' $DST_SIM_GEN23 ;;
  esac
}

if [ -n "$DRY" ]; then
  echo "  submit trees $sample ($mode, $files_per_job files per job): $SUBMISSIONBASE -> $tree_dir"
  wait_for_jobs ${JOBPREFIX}trees_$prefix
  if [ $mode != test ]; then write_tree_list $tree_list $tree_dir; fi
  exit 0
fi

# ---- DST list of the data set (created when missing)
mkdir -p lists/$DATASET
dst_list=lists/$DATASET/dst_$prefix.list
if [ ! -s $dst_list ]; then
  dst_files > $dst_list
  echo "===> created $dst_list ($(wc -l < $dst_list) files)"
fi

# ---- build
build_program $step_dir exp_sim_to_photons $step_dir/defall.sh || exit 1

# ---- inputs on lustre: tree-step calibration start and parameters (read as ../parameters.conf)
mkdir -p $SUBMISSIONBASE/corr
rsync -a $R/inputs/trees/ $SUBMISSIONBASE/corr/
write_tree_parameters $SUBMISSIONBASE/parameters.conf $SUBMISSIONBASE/corr

# ---- job list: one comma separated DST list per job
job_list=$SUBMISSIONBASE/jobs_$mode.list
if [ $mode = test ]; then
  head -1 $dst_list > $job_list
elif [ $mode = missing ]; then
  group_files_per_job $files_per_job < $dst_list | skip_finished_jobs $tree_dir $prefix > $job_list
else
  group_files_per_job $files_per_job < $dst_list > $job_list
fi
if [ ! -s $job_list ]; then echo "===> nothing to submit"; exit 0; fi
echo "===> $sample: $(wc -l < $job_list) jobs -> $tree_dir"

# ---- submit (sendScript.sh: HADES template), wait, tree list
export OUTPUTDIR=$tree_dir FILENAME=$prefix PROGRAM=exp_sim_to_photons PAR5=$tree_mode PAR6=$events PAR7=
export RESOURCES="--mem=4000 --time=0-6:00:00"
export JOBARRAYFILE=jobarray_trees_${DATASET}_$prefix.dat FILELIST=$job_list NFILESPERJOB=1
export SLURM_SINGULARITY_CONTAINER=$SIF SBATCH_JOB_NAME=${JOBPREFIX}trees_$prefix
bash sendScript.sh | tail -1
wait_for_jobs ${JOBPREFIX}trees_$prefix
if [ $mode != test ]; then write_tree_list $tree_list $tree_dir; fi
