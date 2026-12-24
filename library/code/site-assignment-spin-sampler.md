---
title: Global spin redraw with a Hungarian-style site assignment
kind: sampler
origin: ours
author: ChatGPT Codex
link: https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/follow/assign.py
licence: Apache-2.0
models: HEG2D, HEG3D
formulas: localized-spin-recoloring
tests: BCC54 full redraw at perfect localization in release/data/checks.json, 128 twist 10 bank proposal comparison in follow/data/assign0.json
experiments: Q-06
added: 2026-12-23, Codex
---

**What it does**

On branch codex/heg-q06 the [basic proposer](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/run.py#L114-L133) partitions a point cloud into two equally sized groups by a periodic cosine score. In the 2D stripe variant [Stripe.colors](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/follow/assign.py#L19-L42) solves a linear sum assignment with SciPy and groups the points by assigned sublattice. The full redraw samples the exchange count and two random subsets. It returns coordinates reordered up first and the log reverse-to-forward proposal ratio. The optional [conditional refresh](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/mix.py#L8-L32) holds some assignments fixed and samples the remaining colors subject to the up count.

**How to use it**

After the [kernel build and bank preparation](projected-slater-kernel.md), source day/env.sh from the research root and run the following in a scratch checkout to reproduce the comparison on the L10 bank.

~~~bash
research_cpu follow/assign.py
~~~

For a new chain use [Plane](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/plane.py#L23-L46) with spin set to pure and call its redraw on a float64 batch in scaled coordinates, measured up rows first. Add the returned log ratio to twice the change in log amplitude magnitude before Metropolis acceptance. The [2D sampler](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/sample2.py#L28-L84) alternates starting widths, redraws half the initial chains and follows each Hamiltonian move with a global proposal six times in seven or a random opposite-spin exchange otherwise. BCC54 uses the basic proposer.

**Limits**

On the [16-chain 128 twist 10 comparison](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/follow/assign.py#L45-L92), with no held rows, [estimated one-step acceptance](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/follow/data/assign0.json) rose from \(0.0392\pm0.0119\) for cosine ranking to \(0.4429\pm0.0278\) for site assignment. This is a proposal diagnostic on a fixed bank. Test autocorrelation, start and time splits, and spin-reversal-even observables before drawing mixing conclusions. The [localized check](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/release/data/checks.json) tests the basic redraw. For exact ties, verify that the partition remains invariant under relabeling.
