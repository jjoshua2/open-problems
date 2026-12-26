"""Measure actual sampler sweeps under the two discard calls on a tiny spin system."""
import json
import jax
import netket as nk


def measure(chunks, explicit):
    sites = 4
    sampler = nk.sampler.MetropolisLocal(nk.hilbert.Spin(s=0.5, N=sites), n_chains=4, sweep_size=sites)
    state = nk.vqs.MCState(sampler, model=nk.models.RBM(alpha=1), n_samples=16,
                           n_discard_per_chain=0, seed=125, sampler_seed=4321)
    total = 0
    for _ in range(chunks):
        # The historical call asked to discard 255 sweeps and keep one.
        # The corrected collector draws all 256 and throws them away itself.
        state.sample(chain_length=256 if explicit else 1,
                     n_discard_per_chain=0 if explicit else 255)
        steps = int(state.sampler_state.n_steps)
        sweeps, remainder = divmod(steps, sampler.n_chains * sites)
        if remainder:
            raise RuntimeError("Non-integral sweep count")
        total += sweeps
    return total


def main():
    jax.config.update("jax_enable_x64", True)
    runs = []
    for chunks in (1, 16):
        old, new = (measure(chunks, explicit) for explicit in (False, True))
        runs.append(dict(requested=chunks * 256, discard_argument=old, explicit_draws=new))
        if new != chunks * 256:
            raise RuntimeError("Explicit discard did not run the requested number of sweeps")
    print(json.dumps(dict(netket=nk.__version__, jax=jax.__version__, runs=runs), indent=2))


if __name__ == "__main__":
    main()
