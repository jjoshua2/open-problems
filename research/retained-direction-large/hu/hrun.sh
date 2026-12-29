set -e
for u in 8 4; do
 python draw_hub.py "$u" 15891 8 8 12
 python draw_hub.py "$u" 15901 16 96 96
done
for u in 8 4;do
 python draw_hub.py "$u" 15902 16 96 128
done
