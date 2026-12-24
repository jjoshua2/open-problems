# O-23: second response direction for the residual of charge-shell changes

Source: SHELL.md at c3c097e. Baseline: the one-scalar rule delta(M,A,I) = (1,-1,0) chi.b,
whose null-direction (perpendicular) M residual at 25+1, rs 14 is 5.54 +- 1.66 uHa/e.

Reproduction: finite_all.py generalizes spin_null.py to all twelve archived cells and
reproduces the published finite +B/-B table exactly (equal, high, outer, dense).

Second direction (frozen.json, committed before any fresh cell was measured):
  delta(M,A,I) = (1,-1,0) chi.b + (c_M, c_A, c_I) rho2.b,
  rho2 = chi_M + chi_A + chi_I, the net row of the full diagonal oscillator.
  Scales fitted on the six rs 22 cells only (both probe directions, inverse-variance):
  c_M = +0.4435 +- 0.084, c_A = -0.165 +- 0.166, c_I = -0.471 +- 0.030.
  Frozen signs: M +, A -, I -; net G: -. sha256 of frozen.json 14b95c69...694ef.

Blinding caveat: the finite residuals of the retrospective cells (rs 8, 10, 12, 25, 14)
were computed before the freeze, so only the nine fresh cells (rs 20, 30, 35, 40) are blind.

Files: fresh_eval.py (jets + finite contrasts of fresh cells), score.py (residuals, RMS,
sum of squares with delete-chain jackknife), paired.py (pooled residuals, sign tests),
flags.py (screen details of flagged cells).
