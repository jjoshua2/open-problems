#!/bin/bash
set -euo pipefail
source day/env.sh
n=$1
seed=$2
count=$3
label=$4
g=${label}Gas${n}t
c=${label}WC${n}t
for j in 0 1; do
    gas_measure "${g}1$j" $((seed+100*j)) "$n" gasP --rs 30 --tw "$j" --fit localGas$n --burn 1540 --count "$count" --step .091 --leaps 7 --jitter .17
    measure "${c}1$j" $((seed+200+100*j)) "$n" --spin polar --rs 30 --tw "$j" --fit localWC$n --burn 1540 --count "$count" --step .111 --leaps 6 --jitter .17
done
research_cpu day/gascheck.py "${g}10" "${g}11"
research_cpu day/validation.py "${c}10" "${c}11"
research_cpu day/locked.py "${g}10" "${g}11" "${c}10" "${c}11"
research_cpu day/orders.py "${g}10" "${g}11" "${c}10" "${c}11"
