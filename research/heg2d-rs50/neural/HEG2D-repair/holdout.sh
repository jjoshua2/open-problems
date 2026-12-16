set -eu
source env.sh
sha256sum -c prediction.sha256
bash ../HEG2D-hierarchy/compile.sh
for s in 37_P_37_0_ 42_P_21_21_; do
    python ../HEG2D-hierarchy/replicate.py "${s}20"
    python ../HEG2D-hierarchy/generate.py "${s}20" "${s}10"
done
