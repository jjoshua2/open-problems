export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
while pgrep -f "[f]resh.py 40 4096" >/dev/null; do sleep 5; done
cp runs/fresh_40.ck.npz runs/fresh_40.at4096.npz
until ../vver/bin/python fresh.py 40 12288; do sleep 5; done
until ../vver/bin/python fresh.py 70 4096; do sleep 5; done
