# Does one fit on several cells carry better than a fit on one? (U = 8, periodic)

Claim and log: X-hubbard-joint-size-fit on the `research-index` branch.

| File | What |
|---|---|
| `A1`, `A2` | fitted on 6x16 (42+42) alone, two seeds |
| `B1`, `B2` | fitted on 6x16, 8x16 (56+56) and 6x32 (84+84) together |
| `C1`, `D1` | 8x16 alone, 6x32 alone |
| `a1`, `b1` | 3-minute versions of A and B |
| `G1`, `F1` | 6x16 at 44+44 (1/12 holes) alone, and together with 42+42 |
| `h_*` | held-out cells, common samples drawn from A1 (`jreport.py h_*.npz`) |
| `t_*` | after 24 training steps on 8x48 (TA from A1, TB from B1) |
| `g_*`, `c_*` | fits at 1/8 and 1/12 holes on 6x48 at both densities |
| `queue*.sh`, `eval.sh` | the exact commands |

Run `bash build.sh`, then `python3 tjoint.py` (derivatives and symmetry) and `python3 tbuild.py joint-fit/A1.npz` (replay). To carry a fit to a new cell: `python3 jmeasure.py joint-fit/A1.npz 6,64,168 out.npz 1 128 64`. The length must be a multiple of 16.

`joint.py` holds the shared numbers and their map to any torus, `jfit.py` fits them on any list of cells, `jmulti.py` compares fits on common samples.
