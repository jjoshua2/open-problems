cd /home/claude/rsr; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
P=$(pgrep -f "[t]rain_sw.py tr/s50.npz"); while kill -0 $P 2>/dev/null && [ $(date -u +%d%H%M) -lt 310130 ]; do sleep 3; done
A=$(stat -c %Y tr/t50.npz); while kill -0 $P 2>/dev/null && [ $(stat -c %Y tr/t50.npz) = $A ]; do sleep 1; done; sleep 2; kill $P 2>/dev/null; sleep 2
cp tr/t50.npz tr/u50.npz; ../vver/bin/python frozen50.py tr/u50.npz u50 2650 2400 > tr/f50.log 2>&1
