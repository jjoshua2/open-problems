set -eu
source env.sh
for s in 21_P_21_0_30 26_P_13_13_30 37_P_37_0_30 42_P_21_21_30; do
    python draw_new.py "$s"
done
