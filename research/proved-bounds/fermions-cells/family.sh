#!/bin/bash
# family.sh name json [narrow-coarse...] : universal certificate, box 7, then grids 48 and 32
cd /tmp/hub/fw
MEMORY=12 python3 whole.py $1 "$2" '[[1.0,80],[1.0,120,1],[1.0,250,1]]' '[[16,[[0.3,80]]]]' > /tmp/hub/fam_$1.log 2>&1
python3 refine.py $1 48 20 >> /tmp/hub/fam_$1.log 2>&1
python3 refine.py ${1}_g48 32 20 >> /tmp/hub/fam_$1.log 2>&1
