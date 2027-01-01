# Candidate search and rejected screens

A numerical screen chooses which rational arrays to test. For fixed kernel $W$ and envelope $U$ from the parent archive, write the Fourier condition as $z^2\le v$, where $v$ is the signed transform divided by its broadest erfc basis and $z$ is the correspondingly normalized linear field. The factors 1.001 and 0.0006 target margins. Add the necessary linear cuts $2z_0z-v\le z_0^2$ at violating grid points. Use both radial branches of the positive part, the linear compensation cost and box constraints. The objective uses a square 26 proxy. The displayed optimization value divides by the parent kernel label even when varying the field strength. It is unsuitable for a ledger comparison.

[All 75 proposals](proposals.csv) and [iteration traces](iterations.txt) include the five defaults and 70 other searches (60 in the first sweep, ten additional strengths on kernel 50). The sweeps are exploratory. The 11 checked inputs were chosen for coverage and potential improvement, including weaker controls. Nine final HiGHS calls reported unknown status with an infeasible primal iterate. In those runs the script kept the preceding successful arrays. Other runs reached the grid stop or iteration cap. No LP optimum or feasibility claim is needed. Only the separately normalized inputs that passed the all-real interval checks enter the finite comparison.

To try a row use the kernel and eps columns with [search.py](search.py) from this directory. Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 were used. Saved witnesses and exact replay take precedence over regenerating floating-point solver output.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 search.py 20 default /tmp/proposal.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 search.py 50 .163 /tmp/proposal50.json
```

The source reads only the `rs{kernel}.json` member of the [old transfer archive](../../../certified-heg2d-zpf-strict-transfer45/qmbl_zpf_strict2d_transfer45.tar.gz). The working paths and argument selection were adapted for the archive.
