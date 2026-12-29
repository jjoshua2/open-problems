# Preregistered guided-burn research pairs

Check [#632](https://github.com/quantum-many-body-leaderboard/open-problems/pull/632) and [#633](https://github.com/quantum-many-body-leaderboard/open-problems/pull/633) on the frozen equivalent C state. These are independent research measurements. Keep all QMBL heads frozen. All original weights, amplitudes and reference configurations in the [frozen transfer tree](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer) stay unchanged.

Use [verifier 2.7.0rc3](https://github.com/jjoshua2/verifier/tree/ffc393fd7aad81eb2eac5acd3d85ed73bbc514d7) on CPU with NetKet 3.23, guided burn, passive diagnostics and compact second estimator. First sampler 256 ladders × 16 replicas and second 1,024 chains. Each uses 4,096 determinant-guided sweeps, each with N inner exchange attempts, a full-target correction, a separate full-target direct exchange and for PT an exchange round. Then 16 extra ordinary sweeps and ordinary NetKet production. This changes the burn kernel. Each sampler measures 65,536 draws with the original gates. No custom starts, fitting, reweighting or early selection. Four hours per score. Preserve failed checks and warnings.

| State | First seed | Second seed |
|---|---:|---:|
| Pyrochlore 64 | 181106452 | 181106457 |
| Shuriken 96 | 181109672 | 181109683 |

Use the existing pair combination gates. Compare with the submitted estimates and previous same-cell PRs. A pass does not establish a tail law or official record. Keep shorter performance probes separate. In case of technical failure document the reason and reuse the same seeds for any technical replay.
