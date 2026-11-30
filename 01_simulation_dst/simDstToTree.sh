#!/bin/bash
# One sim job: DST of each HGeant input in <input list> (one merged input per line) -> photon tree; trees merged.
#   simDstToTree.sh <input list> <output tree file> <events> <tree program> <DST dir | ->
#   local /tmp; analysisDST: sim/ next to this script; the tree program reads ../parameters.conf; crashed DSTs dropped
list=$1; outfile=$2; nEvents=$3; treeExe=$4; dstDir=$5
here=$(cd $(dirname $0) && pwd)
tmp=/tmp/${USER}_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
rm -rf ${tmp}; mkdir -p ${tmp}/dst
status=0; parts=""; k=0
for in in $(cat ${list}); do
  ((k+=1)); cd ${tmp}/dst
  if ! ${here}/sim/analysisDST ${in} ${tmp}/dst/ ${nEvents}; then
    status=1
    echo "analysisDST failed: ${in}"
    rm -rf ${tmp}/dst/*
    continue
  fi
  dst=$(ls ${tmp}/dst/*_dst_*.root 2>/dev/null | head -1); [ -n "${dst}" ] || { status=1; continue; }
  cd $(dirname ${treeExe}) && ${treeExe} ${dst} ${tmp}/p${k}.root 0 -1 && parts="${parts} ${tmp}/p${k}.root" || status=1
  [ "${dstDir}" = - ] || mv ${dst} ${dstDir}/ || status=1
  rm -rf ${tmp}/dst/*
done
if [ -n "${parts}" ]; then
  if [ ${k} -gt 1 ]; then hadd -f ${tmp}/out.root ${parts} > /dev/null; else mv ${parts} ${tmp}/out.root; fi
  [ -s ${tmp}/out.root ] && mv ${tmp}/out.root ${outfile} || status=1
else status=1; fi
cd /; rm -rf ${tmp}
exit ${status}
