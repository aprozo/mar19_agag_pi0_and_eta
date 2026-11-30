#!/bin/bash
# one model job: line <SLURM_ARRAY_TASK_ID> of the job file: <input> <output> <yShift> <first> <n>
L=$(dirname $1)
read -r in out ysh first n <<< "$(awk "NR==${SLURM_ARRAY_TASK_ID}" $1)"
echo "$(hostname) ${in} ${out} ${ysh} ${first} ${n}"; date
. $L/defall.sh > /dev/null 2>&1
cd $L; export UNIGEN=$L/unigen
root -l -b -q "load.C(\"$L/build\")" "modelFlow.C+(\"${in}\",\"${out}\",${ysh},${first},${n})"
date
