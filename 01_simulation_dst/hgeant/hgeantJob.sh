#!/bin/bash
# One HGeant job: hgeantJob.sh <n>_1 <output file> <events> <work dir>   (HGEANT_*, ETA_GEN_*, MIDRAPIDITY from run.sh)
#   thermal eta -> gamma gamma (gen_eta.C) with the vertices of HGeant file <n>; ini.dat from the template
n=${1%_1}; outfile=$2; nEvents=$3; work=$4/${n}
here=$(cd $(dirname $0) && pwd)
mkdir -p ${work}; cd ${work}
root -l -b -q "${here}/gen_eta.C(\"${HGEANT_VERTEX}/${HGEANT_FILE}_${n}_1_vertex.root\",\"${work}/eta.evt\",${ETA_GEN_N},${ETA_GEN_T},${ETA_GEN_SIGMA_Y},${MIDRAPIDITY},${ETA_GEN_YCM},${n},-1)" || exit 1
in=${work}/eta.evt; tmpl=${here}/${HGEANT_INI_VERTEX}
perl ${here}/replaceIniDat.pl -t ${tmpl} -d ${work}/ini.dat -n ${nEvents} -i ${in} -p ${HGEANT_GEOM} -o ${work}/${HGEANT_FILE}_${n}_.root > /dev/null || exit 1
/cvmfs/hadessoft.gsi.de/install/debian10/6.24.02/hgeant2-7.0/hgeant -b -c -f ${work}/ini.dat > ${work}/hgeant.log 2>&1
status=$?; tail -3 ${work}/hgeant.log
[ ${status} -eq 0 ] && [ -s ${work}/${HGEANT_FILE}_${n}_1.root ] && mv ${work}/${HGEANT_FILE}_${n}_1.root ${outfile} || status=1
cd /; rm -f ${work}/eta.evt ${work}/ini.dat ${work}/hgeant.log ${work}/calor.out ${work}/flukaerr.dat ${work}/*.root; rmdir ${work}
exit ${status}
