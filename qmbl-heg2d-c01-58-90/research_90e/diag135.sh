#!/bin/bash
# usage: diag135.sh snapdir
cd /workspace/c01_58_90
sed -e 's/"75 -" "85 -" "90 -" "95 -" "100 -"/"75" "85" "90" "95" "100" "110" "120"/' diag110.sh | sed "s#\$P lag90.py \$D | tail -6#\$P lag90.py \$D | tail -8#" > /tmp/diag135_gen.sh
bash /tmp/diag135_gen.sh "$1"
