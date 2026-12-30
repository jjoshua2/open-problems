# workers share order.txt through locks; the list can be edited while they run
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2; mkdir -p locks
while true; do did=0
 for c in $(cat order.txt); do [ -f runs/scr_$c.json ] && continue; [ $(cat runs/scr_$c.tries 2>/dev/null | wc -l) -ge 4 ] && continue
  exec 9>locks/$c; flock -n 9 || continue; [ -f runs/scr_$c.json ] && continue; date -u >> runs/scr_$c.tries
  while pgrep -f "[s]creen.py $c" >/dev/null; do sleep 5; done; [ -f runs/scr_$c.json ] || ../vver/bin/python screen.py $c 9>&-; did=1; exec 9>&-; break; done
 [ $did = 0 ] && { echo idle; sleep 60; }
done
