set -euo pipefail
source grid/env.sh
for j in 0 1; do
    gas_measure "gridG64r30A1$j" $((1000000+100*j)) 64 gasP --tw "$j" --fit gridG64r30A --rs 30 --chains 12 --burn 960 --count 1536 --step .099 --jitter .16 --leaps 7
    research_cpu day/gascheck.py "gridG64r30A1$j"
done
for j in 0 1; do
    measure "gridC64r30A1$j" $((1000200+100*j)) 64 --spin polar --tw "$j" --fit gridC64r30A --rs 30 --chains 12 --burn 960 --count 1536 --step .113 --jitter .16 --leaps 7
done
