# Slater-Jastrow-backflow state with an own-energy factor on HEG2D/square_42_P_21_21_30

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi(x)  = phi_a(x) exp(-T u / (1 + (u / w)^2))
    u       = E_b(y) - (1 - s(y)) (n_b(y) - h) - m           E_b = local energy of phi_b, in closed form
    y       = x + K T0 [grad U_b(x) + s(x) grad log|D|(x)]   K = 5e5 / (N rs^2), positions in units of rs
    s       = 1 / (1 + (sum_i |grad_i log|D||^4)^(1/2) / c)

`phi_a = exp(U_a) D` and `phi_b = exp(U_b) D` are ordinary Slater-Jastrow-backflow functions with the same determinant D, so psi has their zeros. The factor is a bounded function of phi_b's own local energy, taken a short way along the drift of the electrons: one short step of imaginary time, written as an explicit function of the positions. `n_b` is the part of the local energy that diverges at the zeros of D. There s goes to zero, and the constant h takes its place. The state is a closed expression: nothing is sampled inside it.

- **U:** a contact term, seven Gaussians and twelve damped Laguerre functions of the pair distance for like and for unlike spins, shells of density and spin-density waves, and one bounded term for three electrons at once. **D:** a pairing determinant of plane waves with pair backflow.
- **Parameters:** 215, of which six in the factor: T = 2.731e-3, T0 = 1.657e-3, w = 1310, m = -31723, c = 76.5, h = 614.
- **Training:** the plain state first (energy -31931.6 ± 1.0), then the factor by formula, then all parameters together by Newton steps that use the local energy of psi, on 4 CPU cores. A forecast from the plain state's samples, [committed before the run](https://github.com/jjoshua2/open-problems/commit/fbce8755), said the unfitted factor would lower the energy by 22.6 ± 1.1; it lowered it by 21.9 ± 0.7. The joint refit gained about 16 more.
- **Provenance:** pair and backflow terms descend from patunz's published states (Apache-2.0). They were refitted here in a new smooth form, and the Laguerre functions are new.
- **Related work:** using the local energy to improve a trial state is an old idea. [Holzmann, Ceperley, Pierleoni and Esler 2003](https://arxiv.org/abs/cond-mat/0304165) derived three-body and backflow terms from it. After a short search we found no earlier state that evaluates its own local energy like this.

Derivation, the rules for the numbers in the factor, forecasts and failures are in [METHOD.md](https://github.com/jjoshua2/open-problems/blob/56e2e70f1099579bf248102158cd9c5b63e03af3/research/fixed-node-26/METHOD.md).

## Measurement

**-31966.6 ± 0.6**, the weighted mean of 3 runs with our own C++ engine. **The verifier itself has not scored this state:** its JAX version is too slow for that on our CPU. The listed variational value is -31840.9 ± 0.4. Our other open entry for this instance, [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43), is a different state at -31923.5 ± 5.0.

| Run, own engine, exact local energy | Samples | Energy |
|---|---:|---:|
| 256 chains from stored positions | 16,384 | -31967.0 ± 0.9 |
| 256 chains from random positions | 16,384 | -31966.2 ± 0.8 |
| the verifier's protocol: 128 chains from random positions, all-electron moves, 42 moves per sample | 16,384 | -31971.5 ± 6.1 |

The first two runs visit the neighbourhood of the zeros more often than psi^2 does and weight the samples back, which gives smaller error bars.

What was checked with the verifier's own code (v1.14.3), output in `log.txt`:

- `logpsi-check` passes: the JAX state agrees with the C++ engine to 9e-12 on 32 configurations.
- Its physics gates pass on 256 of our samples (`gates.py` calls the verifier's functions). `kinetic_paths`: largest difference 2.5e-5 (limit 1e-3), mean 1.8e-7 hartree (limit 7e-6).
- Its statistics on a run with its protocol at a quarter of the length (16,384 of 65,536 samples): **fail**. R-hat of log|psi| is 1.068 (limit 1.05) with only 128 samples per chain. R-hat - 1 falls like one over the length, so a full run should give about 1.02, a warning, as our 26-electron state did (1.022). We did not check that here. The Hill tail index is 1.63 (warn): rare positions next to a zero have very large local energies, so the error bar of that run is less certain than it looks. The guided runs above are there for this reason.

64 chains that started squeezed to 0.2 to 0.85 of the cell all came back to the usual energy and log|psi|. The three-electron term and the factor are bounded, so no cluster can gain much weight from them.

Memory: the second derivatives needed 6 GB for 32 configurations at once and more than 10 GB for the verifier's default of 64. `--chunk-size` bounds them.

## AI involvement

Claude (Anthropic) worked out the form, wrote the code, and trained and measured the state. The account owner set the goals.
