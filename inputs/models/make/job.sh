#!/bin/bash
# one model job: line <SLURM_ARRAY_TASK_ID> of the job file: <input> <output> <yShift> <first> <n>
L=$(dirname $1)
read -r in out ysh first n <<< "$(awk "NR==${SLURM_ARRAY_TASK_ID}" $1)"
echo "$(hostname) ${in} ${out} ${ysh} ${first} ${n}"; date
. /cvmfs/hadessoft.gsi.de/install/debian12/6.36.02/hydra2-7.6/defall.sh > /dev/null 2>&1
cd $L; export UNIGEN=$L/unigen
root -l -b -q "load.C(\"$L/build\")" "modelFlow.C+(\"${in}\",\"${out}\",${ysh},${first},${n})"
date
