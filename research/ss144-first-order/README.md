# ShastrySutherland/square_144_P_J0.7_Jd1: first-order local-energy factor

Research only. Energies are S.S per site. Listed best -0.38359354(182) (yiannosste GCNN).

Host: frozen pair table f in host.npz (sha256 a066fc72b7476460985e9826f804088efbbd74ed94038db715bcf5c0e98906a4), copied from hubbard-x-shastry-sutherland-cpu-route-20261225 at 5f7d4714b.

State: Psi = psi exp(-t a u) (1 - t (1 - a) u), u = E_L - m, a = 1/(1 + (R/q)^2).
Frozen parameters t = 0.3, m = -54.35266736029199, q = 18.607701904845623, chosen from a flat grid on a separate pilot (seed 201).

## Screen (own sampler, 64 chains, half stored and half random starts, 400 burn sweeps, thin 2)
- Host control, seed 101, 3,200 samples: -0.381245(201), matching the earlier -0.381148(120).
- Seed 301, 19,200 samples: -0.385248(56), Hill 2.44, 28.0 combined SE below listed.
- Seed 302, 19,200 samples: -0.385144(62), Hill 2.59, 24.1 combined SE below listed.
- Pooled -0.385201(42), 0.001607 below listed (35.4 combined SE), 0.00396(21) below the host.
- Lowest single local energy -0.705 on seed 301.

## Verifier checks (research-stable 2.9.1, 0cc96966)
- logpsi-check and probe of the C host pass.
- Short second-sampler screen, seed 402, 64 chains, 256 burn sweeps, 4,096 samples: -0.385126(94), Hill 2.71.
- Timing with 3 OpenMP threads in the C host: about 15.5 s per first-sampler sweep and 1.85 s per second-sampler sweep.

## Pair
entry/launch_pair.sh runs verify.py pair into entry/pair-ss144-001 with seeds 51440731 and 88210963.
The verifier has no restart for spin pairs.
