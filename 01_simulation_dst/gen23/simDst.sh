#!/bin/bash
# One sim DST: simDst.sh <HGeant input "delta,smash"> <output DST> <events>
input=$1; outfile=$2; nEvents=$3
here=$(cd $(dirname $0) && pwd)
tmp=/tmp/${USER}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
rm -rf ${tmp}; mkdir -p ${tmp}
cd ${tmp}
status=0
${here}/analysisDST ${input##*,},${input%,*} ${tmp}/ ${nEvents} || status=1
dst=$(ls ${tmp}/*_dst_*.root 2>/dev/null | head -1)
if [ ${status} = 0 ] && [ -n "${dst}" ]; then
  mv ${dst} ${outfile} || status=1
else
  status=1
fi
cd /; rm -rf ${tmp}
exit ${status}
