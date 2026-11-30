#!/bin/bash
# hadd the parts per model (in the container: . common/env.sh; X "bash inputs/models/make/merge.sh")
O=/lustre/hades/user/$(whoami)/flow_models; P=$O/parts
for m in agag_1230_urqmd_cascade agag_1230_urqmd_eos agag_1230_gibuu agag_1580_urqmd_cascade agag_1580_urqmd_eos agag_1580_gibuu; do
  hadd -f $O/$m.root $P/${m}_*.root > /dev/null && echo "$m $(ls $P/${m}_*.root | wc -l) parts"
done
