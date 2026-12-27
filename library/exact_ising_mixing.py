"""Enumerate the two archived eight-site Ising states and the second sampler's transition law.

This explains scorecard diagnostics. It does not change a gate or turn a failed pair into a pass.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

import recheck


def split_scale(values, prob, eig, basis, half=32):
    """Large-chain-count split R-hat limit under stationarity, at a fixed half-chain length."""
    centered = values - prob @ values
    weights = ((np.sqrt(prob) * centered) @ basis[:, :-1])**2
    weights /= weights.sum()
    # Variance of a half-chain mean relative to the marginal variance.
    lags = np.arange(1, half)
    corr = weights @ (eig[:-1, None] ** lags)
    ratio = (half + 2 * (half - lags) @ corr) / half**2
    return float(np.sqrt((half - 1) / (half * (1. - ratio))))


def analyze(logpsi, field):
    from scipy.special import ndtri
    from scipy.stats import binom
    y = np.asarray(logpsi, float)
    if y.shape != (256,) or not np.isfinite(y).all() or field not in (0.5, 2.):
        raise ValueError("Expected a pinned eight-site periodic Ising table")
    x = np.arange(256)
    spins = 1 - 2 * ((x[:, None] >> np.arange(8)) & 1)
    flips = x[:, None] ^ (1 << np.arange(8))
    h = np.diag(-np.sum(spins * np.roll(spins, -1, axis=1), axis=1)).astype(float)
    h[x[:, None], flips] = -field
    psi = np.exp(y - y.max())
    psi /= np.linalg.norm(psi)
    prob = psi**2
    if prob.min() <= 0:
        raise ValueError("Full support is needed")
    exact = float(np.linalg.eigvalsh(h)[0])
    hpsi = h @ psi
    energy = float(psi @ hpsi)
    residual = float(np.linalg.norm(hpsi - energy*psi))
    if abs(energy-exact) > 1e-11 or residual > 1e-10:
        raise ValueError("The checkpoint failed the full-basis eigenvector check")

    # At each proposal choose one site uniformly and apply Metropolis for |psi|^2.
    step = np.zeros((256, 256))
    step[x[:, None], flips] = np.minimum(1., prob[flips] / prob[:, None]) / 8
    proposal_acceptance = float(prob @ step.sum(1))
    step[x, x] = 1. - step.sum(1)
    sweep = np.linalg.matrix_power(step, 8)
    flow = prob[:, None] * sweep
    np.testing.assert_allclose(flow, flow.T, rtol=0, atol=1e-14)
    np.testing.assert_allclose(prob @ sweep, prob, rtol=0, atol=1e-14)
    np.testing.assert_allclose(sweep.sum(1), 1., rtol=0, atol=1e-14)

    # Retained positions can match after a rejection or a sequence of accepted moves.
    same = sweep.diagonal()
    frozen = float(prob @ same**16)
    interval = binom.ppf([.025, .975], 1024, frozen).astype(int).tolist()
    # Similarity transform of the reversible transition for exact lag covariances.
    eig, basis = np.linalg.eigh(sweep * psi[:, None] / psi[None, :])
    order = np.argsort(y)
    median = y[order[np.searchsorted(prob[order].cumsum(), 0.5)]]

    def midranks(v):
        # Population version of average tied ranks, followed by normal scores.
        scores = ((v[:, None] > v[None, :]).astype(float)
                  + 0.5 * (v[:, None] == v[None, :])) @ prob
        return ndtri(scores)

    bulk = midranks(y)
    folded = midranks(np.abs(y - median))
    return dict(n_states=256, field=field, exact_total=exact, rayleigh_total=energy,
                residual_norm=residual, max_local_deviation=float(np.max(abs(hpsi/psi - energy))),
                aligned_probability=float(prob[0]+prob[-1]), aligned_log_gap=float(abs(y[0]-y[-1])),
                stationary_proposal_acceptance=proposal_acceptance,
                stationary_change_fraction=float((63/64) * (prob @ (1.-same))),
                frozen_window_sweeps=16, stationary_frozen_mean=1024*frozen,
                stationary_frozen_central_95=interval, second_eigenvalue=float(eig[-2]),
                relaxation_sweeps=float(1/(1-eig[-2])),
                stationary_split_64=dict(raw=split_scale(y, prob, eig, basis),
                    bulk=split_scale(bulk, prob, eig, basis), folded=split_scale(folded, prob, eig, basis)))


def inspect(pr, cache):
    from flax import serialization
    import jax
    jax.config.update("jax_enable_x64", True)
    sys.path.insert(0, str(recheck.ROOT))
    import verify
    revision = verify.bundle_revision()
    sys.path.insert(0, str(verify.BUNDLE))
    from qrec_verify import external, research
    pin = recheck.checkpoint(pr)
    folder = (cache / str(pr) / pin["weights_sha256"]).resolve()
    args = recheck.inputs(pin, folder)
    inst = json.loads((folder / "instance.json").read_text())
    field = inst["params"]["h"]
    if inst["instance_id"] != "TFIsing/chain_8_P_" + str({67: 2, 68: 0.5}[pr]):
        raise ValueError("Expected the archived control")
    table = serialization.msgpack_restore(Path(args[5]).read_bytes())["params"]["logpsi"]
    state = external.load_state(args[3], args[5], inst)
    try:
        spins = 1 - 2 * ((np.arange(256)[:, None] >> np.arange(8)) & 1)
        loaded = np.asarray(jax.jit(state.model.apply)(state.variables, spins))
        np.testing.assert_array_equal(loaded, table)
    finally:
        state.close()
    return dict(pr=pr, verifier=revision, state=pin["state_sha256"], checkpoint=pin["weights_sha256"],
                instance=research.fingerprint(inst), diagnostic_only=True, claim_ready=False,
                logpsi=table.tolist(), **analyze(table, field))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pr", type=int, choices=(67, 68))
    ap.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qmbl-rechecks")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    result = inspect(args.pr, args.cache)
    with args.out.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print({k: v for k, v in result.items() if k != "logpsi"})
