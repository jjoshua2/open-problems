#!/bin/bash
set -euo pipefail
source day/env.sh
case "$1" in
  64) gas=fixedGas; solid=fixedWC; sg=4; sc=4; count=4096; seed=755000 ;;
  128) gas=dense128t; solid=c128P30t; sg=4; sc=3; count=2560; seed=756000 ;;
  *) exit 2 ;;
esac
n=$1
for j in 0 1; do
    research_cpu day/joint2.py train "${gas}1$j" "localGas${n}t1$j" "$sg" .16 .58 .20 1 1
    research_cpu day/joint2.py train "${solid}1$j" "localWC${n}t1$j" "$sc" .16 .58 .20 1 1
done
for k in Gas WC; do
    research_cpu day/twins.py "local$k${n}t" "local$k$n"
done
bash day/test30.sh "$n" "$seed" "$count" new
