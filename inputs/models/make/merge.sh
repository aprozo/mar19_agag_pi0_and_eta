#!/bin/bash
# hadd the parts per model into MODEL_DIR: bash inputs/models/make/merge.sh (on vae25)
. $(dirname $0)/../../../common/env.sh || exit 1   # LUSTRE_USER, MODEL_DIR, DEFALL
. $DEFALL > /dev/null 2>&1
O=$MODEL_DIR; P=/lustre/hades/user/$LUSTRE_USER/flow_models/parts
for m in agag_1230_urqmd_cascade agag_1230_urqmd_eos agag_1230_gibuu agag_1580_urqmd_cascade agag_1580_urqmd_eos agag_1580_gibuu; do
  hadd -f $O/$m.root $P/${m}_*.root > /dev/null && echo "$m $(ls $P/${m}_*.root | wc -l) parts"
done
