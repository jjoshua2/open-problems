# QMBL adapter (state.adapter, 2026-12-16) for the Circular-ResNet + attention states of
# https://github.com/NousResearch/qmbl-nqs-submissions at 4b1faf0 (QMBL issues #2, #3, #4).
# Written by QMBL, not by the entrant: the submitted code has no function the verifier can call.
# maintainer/remeasure.sh copies this file next to evaluate_qmbl.py; the verifier calls
#   --state python:adapter.py:build --params <the entry's .npz>
#
# It builds the network with the hyperparameters of the entrant's evaluation command, loads the
# .npz with allow_pickle=False (every key must match the network, as in the entrant's loader) and
# returns the entrant's own log_psi_unrotated, which adds the 120-degree three-sublattice gauge
# (triangular) or the Marshall sign (square), as one complex128 value per configuration.
#
# Conventions: the verifier passes int8 configurations of shape (n_conf, N), entries +-1 (+1 up),
# site i = x * ly + y. The entrant's network reads site i as row i // L, column i % L of its grid;
# its bond lists are the same flat index pairs as the verifier's on both lattices, so the rows go in
# unchanged. DTYPE is the precision of the network, on the GPU where there is one; the entrant's
# own numbers come from float32. QMBL measures in float64 (2026-12-17): float32 moves the energy by less
# than 1e-7 per site, but its rounding depends on the batch, so the verifier's local-energy check
# (1e-7) and repeat check (1e-8) fail; float64 gives the same log psi in any batch. CHUNK bounds GPU
# memory (the attention layer holds n_conf x 4 x N x N values) and leaves every value unchanged.
import pathlib
import sys

import numpy as np
import torch

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from evaluate_qmbl import CircularResNetAttnNQS, log_psi_unrotated  # noqa: E402

DTYPE = torch.float64
CHUNK = 1024

# instance_id -> (lattice name in the entrant's code, L, channels); depth 6, kernel 3, attention on.
CONFIG = {
    "Heisenberg/triangular_144_P": ("triangular", 12, 64),
    "J1J2/square_144_P_0.45": ("square", 12, 80),
    "J1J2/square_256_P_0.45": ("square", 16, 80),
}


def build(params_path, instance):
    lattice, L, ch = CONFIG[instance["instance_id"]]
    if instance["n_sites"] != L * L or instance["boundary"] != "P":
        raise ValueError(f"{instance['instance_id']}: not the periodic {L} x {L} cluster this state was trained on")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = CircularResNetAttnNQS(L, ch=ch, depth=6, kernel=3, use_attn=True).to(DTYPE)
    expected = set(model.state_dict())
    with np.load(params_path, allow_pickle=False) as z:
        if set(z.files) != expected:
            raise ValueError(f"npz keys differ from the network: {sorted(set(z.files) ^ expected)}")
        sd = {k: torch.from_numpy(np.asarray(z[k])).to(DTYPE) for k in z.files}
    model.load_state_dict(sd, strict=True)
    model.to(device).eval()

    def logpsi(x):
        s = torch.from_numpy(np.array(x)).to(device=device, dtype=DTYPE)
        out = []
        with torch.inference_mode():
            for i in range(0, s.shape[0], CHUNK):
                re, im = log_psi_unrotated(model, s[i:i + CHUNK], lattice)
                out.append((re.double() + 1j * im.double()).cpu().numpy())
        return np.concatenate(out).astype(np.complex128)

    return logpsi
