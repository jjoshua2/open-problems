---
title: Two nested periodic amplitudes and the gradient cross term
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-28. Independent Wide and Refit laws, equivalence of two ways to rescale the fields, weighted gradient identities and same-state replays.
code: two-range-variational-fit
experiments:
experiment_log: X-heg-flex-tail
carries_to: HEG3D
carry_tried: no
added: 2026-12-28, Codex
---

For two additional smooth translationally invariant real log amplitudes A and B let the base local energy be $E_0$ and $K=500000/(N r_s^2)$ in µHa/e. The [one-step identity](translation-weighted-log-step.md) can use either starting point. With brackets denoting the signed normalized base or first-step measure,

$$
 E_{AB} = \frac{\langle e^{2B}(E_A + K|\nabla B|^2)\rangle_A}
                    {\langle e^{2B}\rangle_A}
        = \frac{\langle e^{2(A+B)}(E_0 + K|\nabla A + \nabla B|^2)\rangle_0}
                    {\langle e^{2(A+B)}\rangle_0}.
$$

$E_A$ here is the actual local energy including derivatives. Replacing it with $E_0+K|\nabla A|^2$ inside the weighted expectation generally drops the cross term $2K\langle\nabla A\cdot\nabla B\rangle_{AB}$. For example, it cost about 1.17 µHa/e on the first 64/32 fluid paths, comparable to the entire incremental savings.

For the second [local field](saturated-local-moments.md) at relative scale s one can replace $(X,L)$ by $(X/s,L/s)$ and reduce the uniform background moments by a factor $s^2$ in two dimensions. Multiply the resulting derivatives by $s^{-1}$ and the trace by $s^{-2}$ in the original units. Equivalently replace the squared spacing in the radial kernel by $s^2a^2$ with the same rescaled background. The support must still lie inside the unambiguous minimum-image region. In 3D the volume factor becomes $s^3$ and the angular invariants would need the corresponding rotation group. That carry is untested.

[Wavefunction and controls](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/innerfit.py) · [Two kinetic estimators](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/inner-transfer.md) · [Base-law evaluation](https://github.com/jjoshua2/open-problems/blob/f9ff832780f99b90f8ad8f649908d3064bf6adbd/research/heg-periodic-fields/flex24/innergrid.py).
