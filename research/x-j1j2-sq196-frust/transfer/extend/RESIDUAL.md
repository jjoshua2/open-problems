# Exploratory follow-up on 256 and 384

Decision recorded after inspecting the original 256 holdouts and the first 384 seed. The original experiments stand. In the 0.85/0.7225 pilot, shuriken 384 had an unusually large spread and the newer pyrochlore 256 host looked undercorrected. Their pilots point in opposite directions. Try one fit that minimizes estimated energy plus 0.4 times the squared residual norm about the lowest training Ritz energy. This is a training objective only. The coefficient was chosen after examining the grid on the pilots. Fit separately in the same span using only the original train-*.npz files. Retain the training prediction to assess optimism. No rescaling after the fit.

The new scales are about 1.114/1.401 for the newer 256 host and 0.675/0.426 for 384. The original 256 host is far above the current best even in the training projection and has a sub-2 tail index. The 216 state stays frozen.

Use [residual.py](residual.py) with fresh seeds 902071 and 902137. Require the same tests as [PLAN.md](../PLAN.md), both subgroup fits ≥2 and a >3 combined SE margin versus the index. Also compare the stronger native archive estimates −0.49045(14) and −0.43913(4). Margins are descriptive after selecting cases. Make no new best-state claim based only on these exploratory tests. No retries.
