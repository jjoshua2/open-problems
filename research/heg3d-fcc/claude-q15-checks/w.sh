#!/bin/bash
# worker: takes the next unfinished run; two workers share the list through locks. Seeds are drawn at random once per run, before it starts, and kept in runs/seeds.txt
cd /home/claude/q15; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive SJB=$PWD/libsjb_lu.so; PY=/home/claude/vver/bin/python; mkdir -p locks
J=(); for d in 50 70 30 40 60 80 100; do J+=("137p 137:0 $d 1 first" "137p 137:0 $d 2 second"); done; for d in 70 60 80 100; do J+=("178 89:89 $d 1 first" "178 89:89 $d 2 second"); done
while true; do did=0
 for j in "${J[@]}"; do set -- $j; t=v_$1_$3_s$4; [ -f runs/$t.json ] && continue; [ $(cat runs/$t.tries 2>/dev/null | wc -l) -ge 6 ] && continue
  exec 9>locks/$t; flock -n 9 || continue; [ -f runs/$t.json ] && continue
  grep -q "^$t " runs/seeds.txt 2>/dev/null || echo "$t $($PY -c 'import secrets;print(secrets.randbelow(2**31-1)+1)') $(date -u +%FT%TZ)" >> runs/seeds.txt; sd=$(grep "^$t " runs/seeds.txt | cut -d' ' -f2); date -u >> runs/$t.tries
  $PY vscore2.py runs/$t.json runs/h$1_$3.npz $2 $3 $sd $5 65536 32 >> runs/$t.log 2>&1 9>&-; did=1; exec 9>&-; break
 done; [ $did = 0 ] && { exec 9>&-; echo idle; exit; }
done
