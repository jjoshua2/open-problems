---
title: Stochastic Reconfiguration as Statistical Filtering for Overparameterized Neural Quantum States
authors: Tak Hur
year: 2026
link: https://arxiv.org/abs/2609.23334
code: https://github.com/takh04/sr_filter (not opened)
code_licence: not checked
models: TFIsing, J1J2, Heisenberg
systems: Ising chain of 100 sites; square J1-J2 8x8 periodic at J2 = 0.5; 4x4 test
energy_kind: variational
comparable: yes for 8x8 at J2 = 0.5, after dividing by four (Pauli units)
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** The SR step is a regression, and the damping shift decides how much sampling noise is fitted. The error on held-out samples is U-shaped in the shift: too small fits noise, too large removes useful directions. The author averages four solves with different shifts on independent batches. This cuts the held-out error by 39% on the Ising chain and 14% on J1-J2. But averaging four solves at one well-chosen shift did better on both, 45% and 18%. In five paired training runs the energy change was -1.8e-5 per site in the paper's units, with an interval that includes zero.

**What we use it for:** The test, not the optimiser. Solve on one batch, then measure on a second batch how well the step predicts the local energy, for several shifts. This picks the damping for each state in minutes. It explains why a shift of 1e-6 helped our Ising states, which have fewer parameters than samples, while weak damping trapped the electron-gas trainer (our inference).

**Watch out for:** The paper is about models with 10 to 1,000 times more parameters than samples; ours are the other way round. The gain in final energy is not proven.

**Energies against the listed ones:** for J1J2/square_64_P_0.5 the paired runs end near -1.99448 per site. The paper states that it uses Pauli matrices and that its energies are four times the spin-1/2 values. That gives -0.49862 in our units against a listed -0.498963, so it is worse by 0.00034.

**On our CPUs:** 147,216 parameters for 8x8 and 198,144 for the chain, on an H100 GPU. The held-out test needs only log derivatives and energies we already compute.

**For the electron gas:** A free test of the damping in our gas trainer. Solve on one half of the batch, measure the fit error on the other half, and scan the damping there instead of keeping one value for all densities. We already judge new terms on held-out samples, but found no sign in the index that the damping is chosen this way during training.

Watch out there for:

- The theory and the tests have many more parameters than samples. Ours are about equal in number. That is where a weakly damped regression is noisiest, so the choice of damping should matter even more (our inference).
- Smaller batches for each solve need a larger damping. Tune it again after splitting.
- The lowest fit error for one step is not always the lowest energy after many steps, because soft directions need many steps.

Cost there: The damping scan costs one eigendecomposition per step and no new samples. K separate batches of full size cost K times the sampling. Splitting one batch into K parts costs nothing extra. The study used about 762 GPU hours on H100 cards for its networks, but the rule itself fits our trainer.

**Read:** main text in full, appendices for settings.
