# Independent shuriken 216 stress test

Use the frozen 0.95/0.95 state from [the comparison](../extend/DIRECT.md). Keep both original estimates and their warnings. Make one longer-warm-up comparison with 5% direct full-state proposals, two fixed seeds, 16 chains each and balanced stored and random starts. This tests sensitivity to initialization and thinning. Keep all 32,768 draws. No step fitting, seed selection or replacement runs. Report separately from the earlier 24,576 mixed draws and 98,304 direct draws. The latter remain the primary estimate for an entry, if submitted, with a tail warning.

```sh
# In transfer/ after bootstrap.sh
for seed in 719191 719203
do
  OMP_NUM_THREADS=7 OPENBLAS_NUM_THREADS=1 python run.py extend/shuriken_216.npz "out/long216-$seed.npz" "$seed" .05 --scale .95 --quadratic .95 --burn 512 --chains 16 --steps 1024 --thin 1
done
```

A leaderboard candidate should clear the published variational row by at least three combined SE on each new seed, with finite estimates and consistent starts and seeds. Highlight any Hill estimate below 2. A comparison with #343 is separate. Do not claim a gain over the team's strongest archive from these tests.
