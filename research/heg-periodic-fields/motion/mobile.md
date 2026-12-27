# Do more mobile direct chains recover the missing tail?

[Refit 64 at 31](data/refitGuide64r31s21_22x4096.json) gave estimates of $P(q>30N)$ of .000135 by ordinary direct HMC and .000342 by gradient sampling with reweighting. Here $q=|\nabla\log|\psi||^2$ in scaled coordinates. Only 53 of 393216 direct draws exceeded the threshold. This is a targeted follow-up on a frozen, fully polarized trial, prompted by that discrepancy. The primary observable is the bounded indicator. The earlier energy and balance results remain in the record.

## Protocol and replay

From the HEG research root with the original day libraries, `mxG64r31Refit` model and training metadata, and [refitguide](refitguide.md) summary, run

~~~bash
source motion/env.sh
nice -n 19 python3 motion/mobile.py --cell 64 31 --rep 0 1 --count 4096
# Recheck existing draws only
nice -n 19 python3 motion/mobile.py --cached
~~~

The first invocation spells out the defaults. Repeating the same command resumes from complete jobs. Files are published atomically under `work/motion/mobile64r31b{rep}t{twist}x4096.npz` with coordinates, rows [1,E,T,B] and metadata. The summary is `motion/data/mobile64r31b0_1x4096.json`. Allow about 10–12 minutes on four low-priority CPU cores and 200 MiB of new disk at 64, based on the matched guide cost. Use one process per output. For 128, first complete the two Refit R0/R1 arms and run `motion/refitguide.py --cell 128 31` at its defaults, then substitute `--cell 128 31` in the first command. Other integer densities from 30 through 33 use the same convention.

Each batch runs both twists 10 and 11 with 12 [guarded starts](../day/gas.py), 1376 discarded transitions and 4096 saved transitions per chain. PCG64DXSM uses $48300000+10000[N=128]+1000(r_s-30)+10i+t$, where $i$ is the batch and $t$ is the last twist digit. The default seeds are 48301000, 48301001, 48301010 and 48301011. Changing count with a fixed seed reuses a prefix. The [script](mobile.py) checks disjoint seeds and whole-chain digests against the T/U/V fit and the reference direct and guide jobs, checks the model hash, and records the input summary hash.

## Why the target stays direct

Use [umbrella.leap](../grid/umbrella.py) at $c=3N$. Each kick depends only on position. Even with clipping and tapering each kick and drift has unit Jacobian, and the symmetric composition with momentum reversal is an involution. Draw a fresh standard normal momentum $v$ and step size uniformly within ±16% of .096 at 64 or .081 at 128. After six steps giving $(y,p)$, accept with probability

$$
\min\{1,\exp(2\log|\psi(y)/\psi(x)|+(|v|^2-|p|^2)/2)\}.
$$

Next propose an independent Gaussian displacement of all coordinates with standard deviation $.04\sqrt{64/N}$. Accept by the same formula without the momentum term. Both kernels preserve $|\psi|^2$. The Gaussian move can leave high-gradient points even if the trajectory rejects. Save once after both proposals, retaining repeats. Check the reverse trajectory four times, charge movement, agreement between sampler and measurement log amplitudes, signs and gradient norms, and selected local values on replay.

## Reading the result

* `all` and `twists` give three estimates and all pairwise differences. The reference direct and guide values come directly from the [previous summary](data/refitGuide64r31s21_22x4096.json). Only the guide uses ratio weights. The comparison holds each twist and each batch within its arm at equal weight. Delete-chain errors, broad-minus-narrow starts, early-minus-late times, ratio influence autocorrelation and common blocks use [stats31](../guide31/stats31.py). The contrasts share data. A chain set with zero visits gives a zero empirical error and no useful tail precision.
* `hardMass` is the physical probability. Inspect its chain and block errors, `tau` and effective draws alongside `residence`. Entries and exits count observed changes between saved draws, separately by chain. The lengths include runs clipped by the left or right boundary. The per-kernel accepted entries and exits also count events between saved draws and include the transition to draw zero. Their first axis is trajectory then Gaussian. If raw reference banks exist, `history` shows analogous saved runs. Guide residence describes the tilted dynamics, so compare probabilities after reweighting.
* $E,T,B=T-10^6 q/(2Nr_s^2)$ and the whole-sample contribution `hardB` from the tail are in µHa/e. Near regular simple nodes the direct second moments of B and hardB diverge. Their SEs are descriptive. Agreement on the indicator with more distinct entries would support a mobility explanation. A persistent difference calls for independent runs with different dynamics and longer warm-up before interpreting any energy difference.
