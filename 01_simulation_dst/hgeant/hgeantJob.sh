#!/bin/bash
# One HGeant job: hgeantJob.sh <n>_1 <output file> <events> <eta|urqmd> <work dir>   (HGEANT_*, MIDRAPIDITY from run.sh)
#   eta: thermal eta -> gamma gamma (gen_eta.C) with the vertices of HGeant file <n>; urqmd: UrQMD evt file <n>; ini.dat from the template
n=${1%_1}; outfile=$2; nEvents=$3; type=$4; work=$5/${n}
here=$(cd $(dirname $0) && pwd)
mkdir -p ${work}; cd ${work}
if [ ${type} = eta ]; then
  root -l -b -q "${here}/gen_eta.C(\"${HGEANT_VERTEX}/${HGEANT_FILE}_${n}_1_vertex.root\",\"${work}/eta.evt\",${NETA:-3},${TETA:-0.080},${SIGY:-0.34},${MIDRAPIDITY},${n},-1)" || exit 1
  in=${work}/eta.evt; tmpl=${here}/${HGEANT_INI_VERTEX}
else
  in=${HGEANT_EVT}/${HGEANT_FILE}_${n}.evt; tmpl=${here}/${HGEANT_INI}
fi
perl ${here}/replaceIniDat.pl -t ${tmpl} -d ${work}/ini.dat -n ${nEvents} -i ${in} -p ${HGEANT_GEOM} -o ${work}/${HGEANT_FILE}_${n}_.root > /dev/null || exit 1
/cvmfs/hadessoft.gsi.de/install/debian10/6.24.02/hgeant2-7.0/hgeant -b -c -f ${work}/ini.dat > ${work}/hgeant.log 2>&1
status=$?; tail -3 ${work}/hgeant.log
[ ${status} -eq 0 ] && [ -s ${work}/${HGEANT_FILE}_${n}_1.root ] && mv ${work}/${HGEANT_FILE}_${n}_1.root ${outfile} || status=1
cd /; rm -f ${work}/eta.evt ${work}/ini.dat ${work}/hgeant.log ${work}/calor.out ${work}/flukaerr.dat ${work}/*.root; rmdir ${work}
exit ${status}
