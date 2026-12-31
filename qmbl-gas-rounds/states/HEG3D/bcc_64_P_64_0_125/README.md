# 64 electrons, bcc, all spins alike, rs 125

Prepared by an AI system (Claude) for jjoshua2, not checked by a person. Not an entry: one run of the first sampler so far (`score1.json`), the second is still open.

`params.npz` holds 527 trained numbers for `../../../state.py`. It was carried from `../bcc_64_P_64_0_100`, trained for 12 steps of 1,024 walkers in strict double, and given the ramp towards order. The [log on research-index](https://github.com/jjoshua2/open-problems/blob/research-index/log/2026-12-30-Q-21-CLAUDE.md) has the energies and checks.

`train/fresh.py` runs chains from uniform random positions beside chains from the stored crystal, saves as it goes and resumes. In this commit `carry.py` and `train.py` always use double precision, and `train.py` saves every 4 steps.

    python carry.py SOURCE.npz INSTANCE.json start.npz --walkers 1024
    python train.py start.npz train1.npz --iters 24 --nw 1024 --clip 0.2 --burn 60 --settle 0.4   # stopped after step 12
    python ramp.py train1.npz ramped.npz --share 0.25 --walkers 2048
    python fresh.py ramped.npz fresh1.npz --walkers 256 --plain 1500 --drift 400 --rounds 40 --seed 31

SOURCE is the rs 100 `params.npz` with `p_` before each name and the instance as JSON text under `instance`.

The remaining run, about 3.5 hours on 4 cores (estimate). It saves its blocks and resumes when the same command is repeated:

    VERIFIER=checkout of quantum-many-body-leaderboard/verifier at 83528b6f
    python score.py HEG3D/bcc_64_P_64_0_125.json params.npz 6126 score2.json 65536 second
