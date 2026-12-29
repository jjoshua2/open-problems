# Grouped arms DMRG on Impurity/TB-DMFT-SOC_19

The trial energy is **−219.76691104318792 total**. The frozen variational target is −219.76691098485568. Impurity uses a divisor of one. The two numbers agree at the precision shown in the public table.

This is a complex128 MPS on 60 electron orbitals with maximum bond dimension 960. We ordered the baths by channel, grouped hopping strings by common impurity endpoint, and used the real local gauge with particle number and even block parity conserved. We restored the SOC phases in the exported state. The file includes the physical site order.

The initialization is our own χ256 state on the same instance, generated from scratch with seed 7290 and a requested 12-sweep budget. No other submission supplied weights. We continued one two-site sweep each at 384, 512, 640 and 960, with a seven-iteration local Lanczos cap. The χ768 experiment was a separate branch from χ640. The [reproduction commands](https://github.com/jjoshua2/verifier/blob/a8a1e98cbe38451cfbe520e888f611e652c4880d/experiments/impurity/VARIANCE.md) include software versions and the initial checkpoint hash.

## Measurement

Our local [research verifier](https://github.com/jjoshua2/verifier/tree/4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba) evaluated the exported MPS by deterministic contraction with the original complex Hamiltonian. A separate TeNPy expectation gave −219.76691104318797. Each local measurement cross-checked the contraction with 512 independent Born draws, seeds 7843 and 7844, using the same sampler implementation with no chains or burn-in. These checks do not set the energy or its precision. We disabled the optional second moment in both cards and separately contracted the centered square, obtaining variance 1.74697e−7. The trial state gives a variational energy. It does not certify the ground energy.

Upstream measurement needs Impurity MPS support. See [upstream verifier PR #3](https://github.com/quantum-many-body-leaderboard/verifier/pull/3). The attached log is our measurement, pending independent QMBL scoring.

## AI involvement

The user set the research objective and requested submission. ChatGPT Codex implemented the search, ran the CPU optimization, checked the checkpoint and prepared this entry.
