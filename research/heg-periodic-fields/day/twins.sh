#!/bin/bash
# Unseen validation of the shrinkage rule precedes the joint refit.
set -euo pipefail
source day/env.sh
bash day/metric.sh
research_cpu day/twins.py aligned meanP
research_cpu day/twins.py singlet meanS
research_cpu day/fit2.py score meanS mala10 mala11 refit10 refit11
research_cpu day/fit2.py score meanP refitP10 refitP11
for t in 10 11; do
  research_cpu day/joint2.py train refitP$t moreP$t 2 .11 .72 .24 1
  research_cpu day/joint2.py train refit$t moreS$t 2 .11 .72 .24 1
done
for kind in P S; do
  research_cpu day/twins.py more$kind twin$kind
  research_cpu day/twins.py more$kind twin$kind Amp
done
for t in 10 11; do
  research_cpu day/joint2.py score mala$t twinSAmp
  research_cpu day/joint2.py score mala$t twinS
done
