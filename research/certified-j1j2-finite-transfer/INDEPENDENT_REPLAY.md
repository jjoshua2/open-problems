Root independent fresh-directory 2026-12-24 rerun of the pinned MAG witness verifier and complete finite transfer script passed. All 56 PSD sectors rechecked, parent and tile geometry passed; all 22 rational result rows regenerated matching SHA256 607df610ff03deac6fda41edcaf2a8cf74c148cf2b6ffc4fcf5b0c64694700db.

The exact local dependency copies used to reproduce the transfer are included under `dependencies/` and match DEPENDENCIES.sha256. Reproduce from this directory with:

```
FOLDED_TABLE="$PWD/dependencies/square_transfer_sweep.csv" DIAGONAL_WITNESS="$PWD/dependencies/witness2.json" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u transfer.py
```

Credited finite folded witness origin: LTS #277352; prior archive commit 045e4d9dddd41d0e70793baf745125f21604e92e. Original square-spin v2 witness prior archive commit c9c74f157211ccd1aa33254f9fc33f28f6289041. Both are retained; their numeric witness replay is covered by earlier registry proof packages. No new optimizer or official leaderboard score.