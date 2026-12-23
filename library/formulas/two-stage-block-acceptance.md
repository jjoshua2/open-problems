---
title: Move with a cheap density, correct with the exact one
origin: paper
source: liu-2017
models: all
status: checked
checked_how: 2026-12-23 Claude. Compared Liu et al. Eqs. 4 to 6 with sample_balance.py. On a 6-state chain a palindromic block leaves the target exact to 1e-17, and a block that is not reversible misses it by 7e-3.
code: guided-block-sampler
experiments: E-161
added: 2026-12-23, Claude
---

Run a block of ordinary Metropolis moves for a cheap density $\pi_g$, from x to y. Then accept the block with

$$
A(x\to y)=\min\left[1,\ \frac{\pi(y)\,\pi_g(x)}{\pi(x)\,\pi_g(y)}\right].
$$

The chain then samples the exact density $\pi$. In logs with $R=\log\pi-\log\pi_g$ this is $\min[1,e^{R(y)-R(x)}]$. If it fails, go back to x.

**Symbols:** $\pi=\Psi^2$ including every flow determinant. Both densities may miss a constant factor.

**Holds when:** the whole block obeys detailed balance for $\pi_g$. One Metropolis move does. A sequence of **different** moves does only if it reads the same backwards, or if its order is drawn at random. Five Gaussian moves, eight swaps, then five Gaussian moves is fine. Five Gaussian moves and then eight swaps is not.

**In the code:** [sample_balance.py lines 62 to 84](https://github.com/jjoshua2/open-problems/blob/98e6197b3ed588cba2110b6db11c53f99a250bc1/research/heg2d-rs50/neural/HEG2D-balance/sample_balance.py#L62-L84). The reference density appears in both $\pi$ and $\pi_g$ and cancels, so only the flow part and the fitted guide enter the last test.

**Acceptance to expect:** if R is Gaussian with standard deviation $\sigma$ under $\pi$, and the block forgets its start, about $\mathrm{erfc}(\sigma/2)$. Judge a fitted guide by $\sigma$ on samples it was not trained on.
