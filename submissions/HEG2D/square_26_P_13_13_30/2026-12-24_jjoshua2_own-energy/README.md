# Slater-Jastrow-backflow state with an own-energy factor on HEG2D/square_26_P_13_13_30

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron.

## The state

    psi(x)  = phi_a(x) exp(-T u / (1 + (u / w)^2))
    u       = E_b(y) - (1 - s(y)) n_b(y) - m                 E_b = local energy of phi_b, in closed form
    y       = x + K T0 [grad U_b(x) + s(x) grad log|D|(x)]   K = 5e5 / (N rs^2), positions in units of rs
    s       = 1 / (1 + (sum_i |grad_i log|D||^4)^(1/2) / c)

`phi_a = exp(U_a) D` and `phi_b = exp(U_b) D` are ordinary Slater-Jastrow-backflow functions with the same determinant D, so psi has their zeros. The factor is a bounded function of phi_b's own local energy, taken a short way along the drift of the electrons: one short step of imaginary time, written as an explicit function of the positions. `n_b` is the part of the local energy that diverges at the zeros of D. That part, and the push away from the zeros in the drift, fade out there, so the factor is smooth. The pair potential inside E_b is a cosine series fitted to the Ewald sum. It belongs to the trial state only and does not touch the Hamiltonian.

- **U:** a contact term, seven Gaussians of the pair distance for like and for unlike spins, shells of density and spin-density waves, and one bounded term for three electrons at once. **D:** a pairing determinant of plane waves with pair backflow.
- **Parameters:** 150, of which five in the factor: T = 1.671e-3, T0 = 1.015e-3, w = 1224, m = -31767, c = 65.4.
- **Training:** the plain state first, then all parameters together by Newton steps that use the exact local energy of psi, on 4 CPU cores. The factor and the joint refit lower the energy by about 44 against the plain state.
- **Provenance:** pair and backflow terms descend from patunz's entry for this instance (Apache-2.0) through a refit by ChatGPT Codex, and were refitted here in a new smooth form.
- **Related work:** using the local energy to improve a trial state is an old idea. [Holzmann, Ceperley, Pierleoni and Esler 2003](https://arxiv.org/abs/cond-mat/0304165) derived three-body and backflow terms from it. After a short search we found no earlier state that evaluates its own local energy like this.

Derivation, the rules for the five numbers, forecasts and failures are in [METHOD.md](https://github.com/jjoshua2/open-problems/blob/93c165641a2866004a71994e9cecb06dce6483c2/research/fixed-node-26/METHOD.md).

## Measurement

**-31982.3 ± 0.7**, the weighted mean of three runs with our own C++ engine. **The verifier itself has not scored this version of the state:** on our CPU the JAX state would need about half a day. The listed variational value is -31849.9 ± 0.4. Our other open entry for this instance, [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42), is a different state at -31962.1 ± 1.4.

| Run, own engine, exact local energy | Samples | Energy |
|---|---:|---:|
| 256 chains from stored positions | 32,768 | -31982.9 ± 1.1 |
| 256 chains from random positions | 32,768 | -31981.6 ± 1.0 |
| the verifier's protocol: 128 chains from random positions, all-electron moves, 26 moves per sample | 65,536 | -31982.8 ± 1.5 |

The first two runs visit the neighbourhood of the zeros more often than psi^2 does and weight the samples back, which gives smaller error bars.

What was checked with the verifier's own code (v1.14.3), output in `log.txt`:

- `logpsi-check` passes: the JAX state agrees with the C++ engine to 4e-13 on 32 configurations.
- Its physics gates pass on 256 of our samples (`gates.py` calls the verifier's functions). `kinetic_paths`: largest difference 1.7e-5 (limit 1e-3), mean 3.2e-7 hartree (limit 5e-6).
- Its statistics on the run with its protocol: **warn**. R-hat is 1.022, and the Hill tail index is 1.54. Rare positions next to a zero have very large local energies, so the error bar of that run is less certain than it looks. The guided runs above are there for this reason, and the three agree. All other gates pass.

An earlier version of the state went through the verifier itself at 4,096 samples: -31979.6 ± 5.5. It failed `kinetic_paths` because of a tiny kink where a pair is half a cell apart, and R-hat with 32 samples per chain. The kink is gone from this version.

64 chains that started squeezed to 0.2 to 0.85 of the cell all came back to the usual energy and log|psi|. The three-electron term and the factor are bounded, so no cluster can gain much weight from them.

## AI involvement

Claude (Anthropic) worked out the form, wrote the code, and trained and measured the state. The account owner set the goals.
