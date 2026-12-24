# How to run the full check on a row

Everything lives in `/mnt/project-files/heg3d-fcc-q15` (mirrored every 4 minutes, with the full fit files `runs/hCELL_RS.npz`, fresh samples `runs/s_h*.log` and crowded starts `runs/c_h*.log`). This branch folder holds the code and `params/` (coefficients only).

1. Copy that folder to `/home/claude/q15`, clone the verifier to `/home/claude/ext-verifier`, make a Python 3.13 environment `/home/claude/vver` with the verifier's `requirements.txt`, clone this repository to `/home/claude/open-problems`. The scripts use these paths.
2. `bash build.sh`, then `/home/claude/vver/bin/python t_all.py` and `t_jax.py` (they compare the kernels with the verifier's own Ewald sum and local energy). `t_all.py` reads `/mnt/project-files/heg3d-cubes-q14/runs/b114_10.npz`.
3. Only check a state whose `runs/c_hCELL_RS.log` says `trapped 0 of 128`.
4. Two runs per row, resumable, about 20 to 40 minutes each on 4 free cores:
   `. ./lib.sh; $PY vscore.py runs/v_CELL_RS_s1.json runs/hCELL_RS.npz NU:ND RS 1 first 65536 32` and the same with `s2`, `2`, `second`.
   Cells: `137p` is 137:0, `178` is 89:89. Remove any old `.ck.npz` when the state changed.
5. `$PY entry.py CELL NU:ND RS runs/hCELL_RS.npz` packs `entries/fcc_...` and runs the verifier's logpsi-check. Push that folder on a branch of your own, then `$PY mkentry.py CELL NU:ND RS COMMIT` writes the submission folder to `out/`. If your branch keeps `entries/` elsewhere, change `path` in `mkentry.py`.
6. `kinetic_estimators` often warns at 3 to 4 standard errors. `ktail.py` shows whether the node tail explains it, and `mkentry.py` prints that in the text.

States of 137 polarized and 178 are final once their `.done`, `.sdone` and crowded log exist. A refit would be announced in the index log `2026-12-24-Q-15-CLAUDE.md`.
