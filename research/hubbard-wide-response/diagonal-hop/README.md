# The two-body response state with a diagonal hop t'

Files that differ from (or add to) the folder described one level up; copy them over it and build with `b.sh`. The diagonal hop enters the local energies only, through the environment variable `T2`, for example `T2=-0.2`.
The state itself is of the same form, so the packages for the official verifier don't change. Run `T2=-0.2 python3 test_t2.py` first: it compares the local energies with a direct evaluation.

    T2=-0.2 python3 ptrain.py --out runs/q824 --init start.npz --freeze cn ...      # determinant only; cn (the neighbour table the response engine doesn't support) set to zero
    T2=-0.2 python3 ffeats.py runs/q824_avg.npz runs/f824 10 61
    python3 recl.py state-6x16.npz runs/q824_avg.npz c6.npz                          # response coefficients stretched to stripes 6 apart
    T2=-0.2 python3 ginit2.py runs/q824_avg.npz runs/f824 x 0.1 b824.npz c6.npz      # one fitted number

8x24, t' = -0.2, 1/8 holes, own sampling: determinant -0.7392, with the one-number response -0.74272(43), listed -0.7423.
A free fit of 198 coefficients gains 0.0029(2) held out, no more than the one-number fit (0.0028(4)): the coefficients found at t' = 0 also serve at t' = -0.2.

Joint training of all numbers on 8x24 (`jtrain.py`, 6 steps of 8,192 samples) brings it to about -0.7431; package in `../8x24_t12_-0.2`.

`carry3.py` moves a trained state to another cell and stripe spacing, rows matched by their distance from the nearest stripe. From 8x24 (6 apart) to 8x32 (16/3 apart), untrained: determinant -0.73810(36), and eight training steps on 8x32 don't lower it. With the response refitted by one number: -0.7410(5), gain -0.0038(5) held out. Listed: -0.7420.
