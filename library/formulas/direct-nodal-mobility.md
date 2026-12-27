---
title: Restore local mobility near a node with two direct Metropolis moves
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2026-12-27. Checked trajectory reversals during sampling and compared bounded tail occupancy against two independent samplers at 64/31.
code: refit-tail-mobility
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

A trajectory rejected near a node can repeatedly save the same row. Keep the target $|\psi|^2$ and give a local proposal a separate chance to escape. Use coordinates $x$ in units of $r_s$ bohr for $N$ electrons, real periodic or antiperiodic trial $\psi$, $\ell=\log|\psi|$, $q=|\nabla_x\ell|^2$ and $c=3N$. In these units a half kick adds

$$
 k(x)=\operatorname{clip}_{[-1.1,1.1]}\left(
 \frac{h\nabla_x\ell}{\sqrt{1+\max(0,q/c-1.3)^2}}\right)
$$

componentwise to a standard normal momentum $v$. Use six drifts of length $h$ along the current momentum, each bracketed by two half kicks. Flip final momentum to get $(y,p)$. Each shear preserves volume and the palindrome with the flip is an involution for fixed $h$. Draw $h$ independently per proposal. Accept with probability

$$
 \min\{1,\exp[2(\ell(y)-\ell(x))+(|v|^2-|p|^2)/2]\}.
$$

From the resulting position $z$, including a rejection, propose $z'=z+0.04\sqrt{64/N}\,\xi$ with fresh independent standard normal vector $\xi$ and accept with $\min\{1,\exp[2(\ell(z')-\ell(z))]\}$. Both kernels preserve the direct law. Their ordered composition need not be reversible. Save one row after both moves, including repeats.

[Kick and drift](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/grid/umbrella.py#L18-L30), [acceptance and reversal checks](https://github.com/jjoshua2/open-problems/blob/b5db27e50df5e567f874c8171522f358742a79c9/research/heg-periodic-fields/motion/mobile.py#L22-L63) and [occupancy comparison](../code/refit-tail-mobility.md). Use the bounded indicator $q>30N$ for mixing tests. The [raw kinetic residual](nodal-energy-partition.md) can have infinite variance even if this occupancy agrees between samplers.

**Other problems** (our inference). In HEG3D retune the local width, step and threshold for the additional gradient components.

[Experiment X-heg-cross-motion](../../log/2026-12-27-X-heg-cross-motion-Codex.md).
