set -eu
python add_diag.py
for u in 8 4;do
 python draw_diag.py $u 15891 8 8 12
done
for seed in 15901 15902 15911 15912; do
 for u in 8 4;do
 case $seed in
 15901) python draw_diag.py $u $seed 16 96 96;;
 15902) python draw_diag.py $u $seed 16 96 128;;
 *) python draw_diag.py $u $seed 24 128 160;;
 esac
 done
done
