# Copyright 2026 jjoshua2. Licensed under the Apache License, Version 2.0 (SPDX-License-Identifier: Apache-2.0).
# Apache-2.0. Ground-state energy of the QMBL verifier's own operator for an instance (cross-check).
import sys, json
sys.path.insert(0, "/workspace/hubbard/verifier")
from qrec_verify import instance as I, hamiltonians as Hm
import netket as nk
for iid in sys.argv[2:]:
    H = Hm.build(I.load(iid, root=__import__("pathlib").Path(sys.argv[1]))).hamiltonian
    e = nk.exact.lanczos_ed(H, k=1)[0]
    print(json.dumps({"instance": iid, "verifier_operator_E0": float(e)}))
