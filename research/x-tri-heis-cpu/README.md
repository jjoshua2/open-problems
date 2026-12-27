# Triangular Heisenberg CPU scout (2026-12-26)

Energies are per site in S.S. units (verifier totals are Pauli: divide by 4N).
Research sampling only. No row was beaten, so nothing was packaged and no verifier probe was run.

## Conventions checked
- Lattice and bonds from the pinned verifier `triangular_cluster` / `triangular_dims`.
- C++ local energy of the 120-degree phase times spin Jastrow (pair terms and triangle terms) matches the verifier Hamiltonian on triangular_16_P and triangular_36_P to about 1e-14 relative.
- The projected determinant must include the Marshall factor (-1)^(sum of up-site indices) to match the pair.cpp convention. Without it the Dirac energy is wrong.

## Results (direct sampling)

| row | listed | best state | energy | SE | seeds |
|---|---|---|---|---|---|
| Heisenberg/triangular_144_P | -0.5514765 | Dirac + first-order local-energy factor, t=0.20 | -0.535704 and -0.536984 | 0.001096 and 0.000590 | 31, 47 |
| Heisenberg/triangular_196_O | -0.5137806 | Dirac + factor t=0.25, s=0.02 | -0.507188 and -0.507922 | 0.000610 and 0.000699 | 31, 47 |
| Heisenberg/triangular_256_O | -0.5166797 | Dirac + factor t=0.25, s=0.01 | -0.510933 and -0.511255 | 0.002407 and 0.000460 | 31, 47 |

Other measurements:
- 120-degree phase times translation-class spin Jastrow, SR optimized: 36 sites -0.5217 (exact -0.5604); 144 sites -0.51718(6) and -0.51722(6); open 14x14 still near -0.468 after 200 steps and still falling slowly.
- Bare projected U(1) Dirac state: 144_P -0.5292(7); 196_O -0.4986(10); 256_O -0.4989(10).
- Reweighted second-order scans read low (about -0.545 on 144_P) and were not confirmed by direct sampling. Direct second-order scans stayed near -0.538.
- Spin Jastrow on the Dirac determinant did not improve it. Next-nearest hopping in the Dirac state made it worse. Simple coplanar BCS pairings on 36 sites stayed above -0.49.
- 108_P, 300_P and 324_P were not run: the 144_P scout is 0.015 per site above its listed value.

## Next step
A complex coplanar 120-degree projected BCS/fermion state with a trained pair function, then the bounded second-order local-energy factor, sampled directly. The real Dirac family plateaus near -0.538 on 144_P.
