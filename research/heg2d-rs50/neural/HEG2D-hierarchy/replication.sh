set -eu
source env.sh
for n in 21_P_21_0_ 26_P_13_13_; do
    python replicate.py "${n}20"
    python generate.py "${n}20" "${n}10"
done
