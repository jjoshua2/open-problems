#!/bin/bash
# C-01 90e supervisor (revised 2026-12-23 ~19:32 ET): runs AT MOST ONE 90e walk at a time, in priority order,
# 21:29 ET: w90_base_cont extended to 35 blocks (log|psi| still rising at block 25); w90_stack_cont paused after block 1 via STOP.
# 21:48 ET: w90_base_cont extended to 45 blocks (log|psi| still rising slowly at block 35); w90_base_compr held by STOP.
# 22:03 ET: w90_base_cont extended to 50 blocks (median flat since block 40, mean still rising ~0.3/block as slow chains catch up).
# 22:08 ET: w90_base_cont extended to 55 blocks (median rose again 33.4 -> 35.0 over blocks 45-50).
# 22:22 ET: w90_base_cont extended to 65 blocks (still rising at block 55: mean 36.83, median 36.9).
# 23:10 ET: w90_base_cont extended to 75 blocks (still rising at block 65: mean 38.56, median 38.9, slope ~0.16/block over blocks 60-65).
# 00:05 ET: w90_base_cont extended to 85 blocks (still rising at block 75: mean 40.85, median 41.19, slope ~0.23/block over blocks 66-75).
# 00:35 ET: w90_base_cont extended to 95 blocks (median flat ~40.5 since block 75 but mean still rising ~0.15/block over blocks 76-85; split R-hat 3.4-5.0).
# 01:10 ET: w90_base_cont extended to 105 blocks (mean levelled near 41.8-42.4 over blocks 90-95 but bottom 8 still rising ~0.09/block over 86-95 and split R-hat 3.2-4.5).
# 01:40 ET: w90_base_cont extended to 120 blocks (mean plateaued ~42.0 since block 90, but chain-mean spread still shrinking 4.65 -> 3.88 over 86-95 -> 96-105 and gap bottom8-top24 7.75 -> 7.03).
# 02:18 ET: w90_base_cont extended to 135 blocks (at block 120 still rising: mean 43.26, slope +0.142 +- 0.017 over blocks 114-120; bottom 8 37.94, top 24 45.04; split R-hat 2.3-3.1).
# and launches a walk only when MemAvailable >= MINMEM MB (default 3500). Each walk stops itself at its MAXBLOCKS
# (dir/STOP is touched), then the next queued walk starts. Walks resume from ckpt.pkl after kills.
# Stop everything with: touch /workspace/c01_58_90/w90_STOP
cd /workspace/c01_58_90
echo 1000 > /proc/self/oom_score_adj
MINMEM=${MINMEM:-3500}
# tag outdir start nchains seed maxblocks   (priority order)
Q="stack w90_stack_compr compressed 16 104 25
base w90_base_cont cont 32 101 135
stack w90_stack_cont cont 32 102 25
base w90_base_compr compressed 16 105 25
frozen_half w90_fh_cont cont 32 103 0"
nblk() { if [ -f "$1/ckpt.pkl" ]; then /workspace/hubbard/venv/bin/python -c "import pickle;print(pickle.load(open('$1/ckpt.pkl','rb'))['block'])" 2>/dev/null || echo 0; else echo 0; fi; }
while true; do
  [ -f w90_STOP ] && exit 0
  # if any 90e walk/energy process is alive, wait
  if pgrep -f "walk90_c01.py|energy90.py" >/dev/null || pgrep -f "run90.sh" >/dev/null; then sleep 30; continue; fi
  launched=0
  while read tag out start nch seed mb; do
    [ -z "$tag" ] && continue
    b=$(nblk $out)
    if [ "$b" -ge "$mb" ]; then touch "$out/STOP"; continue; fi
    [ -f "$out/STOP" ] && continue
    av=$(free -m | awk '/^Mem:/{print $7}')
    if [ "$av" -lt "$MINMEM" ]; then echo "[super] wait: avail ${av} MB < ${MINMEM} $(date)" >> super90.log; launched=1; break; fi
    mkdir -p $out
    echo "[super] launch $tag $out $start block=$b/$mb avail=${av}MB $(date)" >> super90.log
    MAXBLOCKS=$mb setsid nohup ./run90.sh $tag $out $start $nch $seed 10 1.2 >/dev/null 2>&1 </dev/null &
    launched=1
    sleep 60
    break
  done <<< "$Q"
  if [ $launched -eq 0 ]; then echo "[super] queue finished $(date)" >> super90.log; exit 0; fi
  sleep 30
done
