#!/bin/bash
# Transport-model flow histograms (agag_<1230|1580>_{urqmd_cascade,urqmd_eos,gibuu}.root) on the virgo farm, host shell:
#   bash jobs.sh [submit]      job array of modelFlow.C over the model event files; then bash merge.sh
here=$(cd $(dirname $0) && pwd); R=$(cd $here/../../.. && pwd); SIF=/cvmfs/vae.gsi.de/vae25/containers/user_container-production.sif
L=/lustre/hades/user/$(whoami)/sub/flow_models; O=/lustre/hades/user/$(whoami)/flow_models/parts; S=/lustre/hades/user/sudol
UNIGEN=${UNIGEN:-$HOME/scratch/pi0/work/flow_models/unigen}
mkdir -p $L/lists $L/log $O; : > $L/jobs.dat
rsync -a $here/modelFlow.C $here/load.C $here/job.sh $R/common/defall.sh $L/; rsync -a $UNIGEN/ $L/unigen/
# 1.23: UrQMD cascade and EoS (y_cm frame of the files: 0.741), GiBUU (cm frame)
for i in $(seq 0 14); do echo "$S/urqmd/UniGen/agag123_urqmd_cascade_UniGen.root $O/agag_1230_urqmd_cascade_$i.root 0.741 $((i*1900000)) 1900000"; done >> $L/jobs.dat
for i in $(seq 0 4); do echo "$S/urqmd/AgAg1230MeV_EOS1/UniGen/agag123_urqmd_EOS1_UniGenTot.root $O/agag_1230_urqmd_eos_$i.root 0.741 $((i*1000000)) 1000000"; done >> $L/jobs.dat
G=$S/gibuu_2021/AgAg/123
for d in Cent0_10_Tau150_CoulombOn_smallSteps_EOS5 Cent10_20_Tau150_CoulombOn_smallSteps_EOS5 Cent20_30_Tau150_CoulombOn_smallSteps_EOS5_new Cent30_40_Tau150_CoulombOn_smallSteps_EOS5; do
  c=${d%%_Tau*}; ls $G/$d/*/EventOutput.Real.oscar > $L/lists/all.tmp; split -n l/4 -d $L/lists/all.tmp $L/lists/gibuu123_${c}_
  for f in $L/lists/gibuu123_${c}_??; do mv $f $f.list; echo "$f.list $O/agag_1230_gibuu_${c}_$(basename $f | tail -c 3).root 0 0 -1"; done >> $L/jobs.dat
done
# 1.58: original inputs and settings (y shift 0.83 for UrQMD)
U=$S/gibuu_2021/AgAg/UniGen
for i in $(seq 0 4); do echo "$U/UrQMD_EOS_UniGen_centr00to40.root $O/agag_1580_urqmd_eos_$i.root 0.83 $((i*1320000)) 1320000"; done >> $L/jobs.dat
ls $U/UrQMD_CASCADE_UniGen_centr00to40_part{1,2,3}.root > $L/lists/urqmd158_cascade.list
for i in $(seq 0 9); do n=2000000; [ $i -eq 9 ] && n=-1; echo "$L/lists/urqmd158_cascade.list $O/agag_1580_urqmd_cascade_$i.root 0.83 $((i*2000000)) $n"; done >> $L/jobs.dat
for c in 00to10_fullStat 10to20 20to30 30to40; do echo "$U/GiBUU_UniGen_centr$c.root $O/agag_1580_gibuu_${c%%_*}.root 0 0 -1"; done >> $L/jobs.dat
rm -f $L/lists/all.tmp; n=$(wc -l < $L/jobs.dat); echo "===> $n jobs in $L/jobs.dat"
[ "$1" = submit ] && SLURM_SINGULARITY_CONTAINER=$SIF sbatch --array=1-$n --mem=4000 --time=0-8:00:00 -p main -J flow_models -D $L --output=$L/log/%A_%a.out -- $L/job.sh $L/jobs.dat
