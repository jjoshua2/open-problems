---
title: Removing nodal and support-mismatch pathologies in Variational Monte Carlo via blurred sampling
authors: Z.-Q. Wan, R. Wiersema, S. Zhang
year: 2026
link: https://arxiv.org/abs/2603.18148
code: https://github.com/therooler/nqs (linked in the paper, not opened)
code_licence: unknown
models: J1J2, Heisenberg, HEG2D
systems: two fermions on a ring; J1-J2 square 6 x 6; spin dynamics
energy_kind: none
comparable: no: a sampling method
read: part
experiments: 
entries:
added: 2026-12-24, Claude
---

**Main result:** after ordinary sampling, move each configuration with probability q to a random neighbour, then weight it by p/r, where r is the density that the move creates. The weights never exceed 1/(1-q), and at least a share 1-q of the samples stays effective at any size. Near nodes this removes heavy tails in the gradient, and on lattices it also reaches configurations where psi is zero but H psi isn't.

**What we use it for:** our second-order states have tail indices of 1.4 to 2.1, below or near the limit of 2 for a finite variance, and fits with the factor in place ran away while their forecasts looked good. Both are what this method is for. Use it when tuning the six numbers of the factor, when fitting the pair state, and for a second error bar in our own energies.

**Watch out for:** it can't change the leaderboard verifier, which samples |psi|^2 itself, so its tail warning stays. That it would cure our failed refit is our inference: the refit may also have failed through overfitting to few samples. Exact weights need the amplitudes of all configurations that can lead to the new one. A local-energy evaluation computes those already, but for a state with our factor each of them needs its own local energy.

**Energies against the listed ones:** no cell matches.

**On our CPUs:** for a plain pair state on a lattice the extra cost is close to nothing, because the neighbour amplitudes are computed anyway. A few dozen lines on top of our sampler. Try q = 0.5 first; the paper finds the result insensitive to q over a broad range.

**For the electron gas:** An independent check of our [kinetic guide](../formulas/kinetic-guide-distribution.md), which cures the same disease. It also supports our choice not to sample a plain power of the wave function, because those weights get exponentially worse as electrons are added.

Watch out there for:

- The weight needs the wave function at all 2dN neighbours of the sample. With backflow each neighbour is nearly a full new evaluation, so our guide, which only needs a gradient, should be cheaper (our inference, not timed).
- The paper shows stability of the training. It does not claim a lower final energy for the gas in a table.

Cost there: The paper uses 512 samples, a message-passing state with 97 plane waves and four A100 GPUs. Blurring raised the time per step from 0.57 to 0.76 seconds. We can use the idea alone. The best place is high density with small N, such as 18 electrons at rs 2, where the zeros matter most (our inference).

**Read:** problem, construction, guarantees and the frustrated-magnet example.

**Our work on it:** claims [X-pyrochlore-128-sum](../../claims/X-pyrochlore-128-sum.md).
