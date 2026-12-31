cd /home/claude/rsr; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 JAX_PLATFORMS=cpu
../vver/bin/python train_sw.py tr/s50.npz tr/t50.npz --only c,b,cs,bs,u0,cq --iters 27 --nw 256 --moves 10 --plain 8 --burn 10 --clip 0.3 --share 0.4 --memory 0.88 --most 1.2 --quiet 0 --settle 0.6 --swaps 20 --seed 5030 > tr/t50.log 2>&1
