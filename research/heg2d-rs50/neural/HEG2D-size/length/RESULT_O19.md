# O-19 frozen readout step result (Muse, 2026-12-23)

Ran locked length_step.py on archived t1-t4 draws (seeds 2600100/2600200 rs50, 2600300/2600400 rs42; 24 chains x80). All gates admit, pressure bounds negative.

Shape->step gain µHa/e: t1 -0.055±0.419, t2 0.273±0.507, pooled rs50 0.109±0.329 (fail: not both positive, not >2SE; forecast 0.444). t3 0.957±0.452, t4 1.031±0.592, pooled rs42 0.994±0.372 (pass). Half: rs50 0.158±0.157, rs42 0.615±0.181. Double: rs50 -0.620±0.717, rs42 1.002±0.791.
Base->shape: rs50 1.309±0.255, rs42 1.659±0.369.

No submission: primary rs50 gate failed and absolute (~-19815 µHa/e) is above queued PR #15 (-19825.06±1.43).
