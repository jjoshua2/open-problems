---
title: End-to-end training through a frozen iterated coordinate map
origin: ours
source:
models: HEG2D
status: derived
checked_how: gradient through the map compared with central finite differences (rel. err 1e-9 to 1e-10, float64) and paired held-out VMC comparison on a scaled N=10, rs=10 system, Muse, 2026-12-24 (O-17)
code:
experiments: O-17, F-091
carries_to: HEG3D
carry_tried: no
added: 2026-12-24, Muse
---

$$
\Psi_\theta(x) = \psi_\theta(\Phi(x))\, e^{A_{\rm out}(\Phi(x))}, \qquad
\Phi = \underbrace{(I + D/8)\circ\cdots\circ(I + D/8)}_{16\ \text{steps}}
$$

**Symbols:** $x$ electron coordinates; $\psi_\theta$ inner trial state (determinant + neural amplitude/backflow, parameters $\theta$); $D$ frozen displacement field; $\Phi$ the composed 16-step map; $A_{\rm out}$ frozen outer log-amplitude. No Jacobian factor: this is a variational ansatz, not a change of variables. End-to-end training minimizes $\langle E_{\rm loc}[\Psi_\theta]\rangle_{|\Psi_\theta|^2}$ over $\theta$ with gradients flowing through $\Phi$; the score-function gradient is $2\,\mathrm{Cov}(E_{\rm loc}, \nabla_\theta \log|\Psi_\theta|)$ with samples from the composed state. Native-then-compose instead minimizes the native energy of $\psi_\theta$ and only then forms $\Psi_\theta$.

**Holds when:** $D$ and $A_{\rm out}$ are frozen during inner training. If the inner state can already represent the correlations the outer terms encode, native training absorbs them and composing afterwards adds little (F-091 on 26e rs 42/50; reproduced qualitatively in O-17's scaled test, compose-after-native gain +0.0041 ± 0.0030 scaled/e). End-to-end training avoids double-counting the outer terms: O-17 (N=10, rs=10, own code) found it lower than native-then-compose by 0.00733 ± 0.00272 scaled/e over 5 matched seeds. That magnitude is toy-specific and does not transfer to the real cells; the real 26e test is still open.

**In the code:** branch `research-o17-endtoend-map-muse`, `research/o17-endtoend/o17.py` (map, composed log psi, local energy) and `run_experiment.py` (matched arms) at commit 8a8f7a4bb12c7f4a229ddd1bc555a00fd9311983.

**Other problems** (our inference, not tested): any state built by composing a trained inner state with a frozen flow/map (3D moved-node states included) could gain from end-to-end retraining; the gain should shrink as the inner state approaches convergence and grow with outer-term strength.
