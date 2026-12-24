"""Start for a balanced cell from the jointly trained state of the thread "Train electron gas across sizes" (18 to 74 electrons, rs 10 to 50).

    python joint_start.py joint7.npz out.npz             env NE, RS: the shared numbers, turned into this cell's parameters
    python joint_start.py refit_joint_58@20.npz out.npz  the same after that thread's refit of this cell

joint_law.py is a copy of research/joint-cells/law.py, branch claude/project-thread-tsmlst.
"""

import sys

if __name__ == "__main__":
    SOURCE, OUT = sys.argv[1:3]

import numpy as np

import joint_law
import newton as nw
import transfer

if __name__ == "__main__":
    z = np.load(SOURCE)
    if "theta" in z.files:
        assert tuple(z["cell"]) == (nw.N, nw.RS), "this file is for another cell"
        theta, x = z["theta"], np.resize(z["x"], (256, 2 * nw.N))
    else:
        theta, x = joint_law.cell(z["Q"], nw.N, nw.RS, str(z["basis"])), None
    state = {k: v.copy() for k, v in joint_law.unflat(theta).items()}
    nw.save(OUT, state, None, None, 0, transfer.equilibrate(state, x))
