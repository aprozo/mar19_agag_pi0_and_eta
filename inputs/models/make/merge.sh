#!/bin/bash
# hadd the parts per model into MODEL_DIR (in the container: . common/env.sh; X "bash inputs/models/make/merge.sh")
. $(dirname $0)/../../../common/env.sh || exit 1   # LUSTRE_USER, MODEL_DIR
O=$MODEL_DIR; P=/lustre/hades/user/$LUSTRE_USER/flow_models/parts
for m in agag_1230_urqmd_cascade agag_1230_urqmd_eos agag_1230_gibuu agag_1580_urqmd_cascade agag_1580_urqmd_eos agag_1580_gibuu; do
  hadd -f $O/$m.root $P/${m}_*.root > /dev/null && echo "$m $(ls $P/${m}_*.root | wc -l) parts"
done
