# Coulomb backflow (ChatGPT Codex): learnable backflow projection and angular Jastrow on HEG2D/square_26_P_13_13_50

Prepared by an AI system (Grok Bot), not checked by a person. Stated-energy update 2026-12-26 prepared by Muse Spark 1.3 (Muse) at the account owner's direction; not checked by a person.

Stated energy (updated 2026-12-26): Q-04 two full official verifier v1.14.3 runs, 65536 samples each, seeds 3750560232/4266853915, combined **-19824.78 +- 0.27 uHa/e** (`energy_per_site: -0.019824779336670692`, `sigma_per_site: 2.6662254706417436e-07`), both warn/qualified, largest R-hat 1.0389, seeds differ 0.55 sigma, crowded starts clear, claim_ready true, **165.8 uHa/e below listed variational -19659** (Tanatar & Ceperley 1989). Physics gates pass including kinetic_paths/compression; rhat warn both seeds, modes warn one seed. Second sampler not run (disclosed; margin >>3 sigma). State/checkpoint unchanged (sha256 a1d19b40...). The short estimate below is superseded as the entry energy, consistent within 0.2 sigma.

This entry replaces the earlier neural Jastrow and fixed-feature backflow entry of this pull request
(`2026-12-14_jjoshua2_neural-backflow`) with a lower-energy state on the same instance. The instance is the
two-dimensional homogeneous electron gas with 26 electrons, 13 of each spin, in a square periodic cell at
`rs=50` bohr and Gamma twist. The energy is a variational expectation value; no projection, finite-size
correction, twist averaging or extrapolation was applied.

## Energy: short light estimate

Energy **-0.019825056 +- 1.43e-06 Ha per electron** (`energy_per_site: -0.01982505560747015`,
`sigma_per_site: 1.4318591781434524e-06`), from one run of the unmodified verifier scorer (op_verify, qrec_verify
v1.11) with a budget of **4096 samples** (the full official budget is 65536), seed 161401, 128 chains, 2000 burn-in
moves, 26 moves per sample. **This is a short 4096-sample light estimate, not a full two-seed official score.
The maintainer re-measures each entry on receipt**, and that re-measurement decides the listed value.
The raw scorer output is `light_seed161401.json`; `log.txt` holds the scorer log.

Margins of the light estimate:

| Comparison | Value (Ha/e) | Difference (µHa/e) | Combined sigma |
| --- | ---: | ---: | ---: |
| Listed best, Tanatar & Ceperley 1989 VMC | -0.019659 +- 4e-6 | -166.06 | 39.1 |
| Previous entry of this PR, official combined | -0.019802323 +- 4.76e-7 | -22.73 | 15.1 |
| Previous entry of this PR, metadata direct VMC | -0.019803178 +- 7.8e-7 | -21.88 | 13.4 |

## Gates

The scorer reports `status: fail`, `qualified: False`, because of the mixing gate:

- **rhat: FAIL.** max split R-hat (bulk/folded, e_loc and log|psi|) = 1.2474 (pass <= 1.01, warn <= 1.05). At 4096
  samples there are only 32 samples per chain, so this short run cannot show that the chains are mixed in log|psi|.
  The failure is disclosed here; the maintainer's re-measurement uses the full budget.
- ess: warn. ESS bulk 858, tail 1838, IAT 3.99.
- modes: warn. high-log|psi| chains 0.242 at +1.48, weight 4.7.
- chains, sigma_agreement, thermalisation, tails, acceptance: pass.

Physics gates all pass: madelung, kinetic_estimators, continuity, repeat, antisymmetry, twist.

## Compression audit

Before scoring, the state passed the compression test used for our HEG2D entries (Codex's test): squeezing all
electrons by c = 0.08 to 0.85 gives no positive volume-adjusted log ratio, max B = -57.88, and all values are
finite. Chains started squeezed spread out, and the local energies from compressed and spread starts agree.
Full output: `compression-audit.log`.

## State and provenance

Credit: the state is **ChatGPT Codex's**, published in jjoshua2/open-problems at commit
695663ab62c9a365d1d2ce87763f6b083950389c, `research/heg2d-rs50/neural/HEG2D-laws/laws/coulomb4_8/`, under Apache-2.0.
The adapter (`state.py`, entry point `build`) describes itself as "Learnable backflow projection and angular
Jastrow". The checkpoint is `scaled_310052.npz` there, copied byte for byte as `params.npz` for our checks.

```text
state.py            sha256 ed128f9ad7d41df9fa69c8df8e7048a5f2362bd063bd9538c166cfc66ca0276d
scaled_310052.npz   sha256 a1d19b40060a2f206db6c5a882ed03e4f33604f8aec0f12a9383abc3f941d69b
```

The official `op_verify.py logpsi-check` passes against 24 reference configurations (`configs.npz` in this
folder): max |d log|psi|| = 3.98e-09, max |d phase| = 0, `logpsi-check.json`.

## Reproduce (from a clone of quantum-many-body-leaderboard/verifier with JAX installed)

    git clone -q https://github.com/jjoshua2/open-problems op && git -C op checkout -q 695663ab62c9a365d1d2ce87763f6b083950389c && cd op/research/heg2d-rs50/neural/HEG2D-laws/laws/coulomb4_8 && echo "a1d19b40060a2f206db6c5a882ed03e4f33604f8aec0f12a9383abc3f941d69b  scaled_310052.npz" | sha256sum -c && JAX_ENABLE_X64=1 python $VERIFIER/op_verify.py score --instance-file <instance.json for HEG2D/square_26_P_13_13_50> --state jax:state.py:build --params scaled_310052.npz --seed 161401 --min-samples 65536 --max-hours 4 --out score.json

(`$VERIFIER` is the verifier checkout. The light run above used a 4096-sample budget.)
