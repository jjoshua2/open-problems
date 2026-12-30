cd /home/claude/rsr; export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4 JAX_PLATFORMS=cpu
while pgrep -f "[t]rain_sw.py tr/s40.npz" >/dev/null; do sleep 2; done
../vver/bin/python train_sw.py tr/t40.npz tr/u40.npz --only c,b,cs,bs,u0,cq --iters 18 --nw 256 --moves 10 --plain 8 --burn 10 --clip 0.3 --share 0.4 --memory 0.88 --most 1.2 --quiet 0 --settle 0.65 --swaps 20 --stat tr/t40.npz.stat.npz --seed 4031 > tr/u40.log 2>&1
../vver/bin/python frozen.py tr/u40.npz u40 2606 3300 > tr/f40.log 2>&1
