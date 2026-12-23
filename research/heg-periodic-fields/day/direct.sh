#!/bin/bash
# The first frozen 64 coefficients, then an enlarged independent training set.
set -euo pipefail
source day/env.sh
research_cpu day/fit2.py score pilot base64 base10 base11 step10 step11
measure transfer64 721000 64 --fit pilot --count 1024
measure transfer11 721100 128 --tw 1 --fit pilot --count 1024
measure transfer10 721200 128 --tw 0 --fit pilot --count 1024
measure ferro64 721300 64 --spin polar --count 1216
measure ferro10 721400 128 --tw 0 --spin polar --count 1216
measure ferro11 721500 128 --tw 1 --spin polar --count 1216
research_cpu day/fit2.py train base64 singlet64 .04 .35 .9
research_cpu day/fit2.py score singlet64 transfer64 base10 base11 step10 step11
research_cpu day/fit2.py train ferro64 aligned64 .04 .35 .9
research_cpu day/fit2.py score aligned64 ferro10 ferro11
for j in 0 1; do
    research_cpu day/fit2.py train base1$j singlet1$j .055 .35 .9 1.3 128
    research_cpu day/fit2.py score singlet1$j step10 step11
    research_cpu day/fit2.py train ferro1$j aligned1$j .055 .35 .9 1.3 128
done
measure ferro6411 721600 64 --tw 1 --spin polar --count 1216
research_cpu day/locked.py ferro6411 ferro10 ferro11
