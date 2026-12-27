# Do gradient tails explain Refit fluid kinetic imbalance?

[X-heg-cross-motion](plan.md) diagnostic on the frozen, fully polarized [Refit](refit.md) states. The R0 and R1 direct results are already visible. This transfers the Cross [smooth partition](control.md) to each Refit fluid with fresh independent guide draws. It leaves the panel estimates untouched. There is no fit, coefficient selection or sample rejection during analysis.

## Replay

Run from `research/heg-periodic-fields` with assertions enabled, the day/grid CPU libraries, both twists of the R0 and R1 fluid banks in `work/day`, and their day, motion and readout JSONs. The original `mxG{N}r{rs}Refit` state and matching training manifest must be present.

~~~bash
source motion/env.sh
nice -n 18 python3 motion/refitguide.py --cell 64 31 --rep 21 22 --count 4096
# Repeat from existing banks only
nice -n 18 python3 motion/refitguide.py --cell 64 31 --cached
# Optional additional cells with complete R0/R1 banks
nice -n 18 python3 motion/refitguide.py --cell 64 30 --cell 64 32 --cell 64 33
~~~

The first command spells out the defaults. Both twists always run. A single `--rep 21` run can be extended with `--rep 21 22`. Counts must be even and at least 64. Repeat the same command to resume at completed jobs. One process per output. Each guide job publishes a single NPZ atomically under `work/motion/guide{model}t1{t}s{rep}x{count}.npz` with positions, rows and configuration. The default summary is `motion/data/refitGuide64r31s21_22x4096.json`. A replay regenerates that summary. The default four jobs add about 203 MiB at 64, 395 MiB at 128. Budget roughly 8–20 and 20–50 minutes respectively on four low-priority CPU threads, under 2 GiB RAM at these counts. These estimates extrapolate from earlier [64](../grid/data/umbrellagridG64r31Dt10s1.json) and [128](../grid/data/umbrellaguide31GCrosst10s11.json) guide runs. They exclude generating the direct banks.

[The script](refitguide.py) uses [umbrella.sample and analyze](../grid/umbrella.py) on 12 chains for 1376 burn and 4096 retained transitions per job by default. Each transition uses a six-step tapered HMC proposal plus a Gaussian random walk. The [guarded starts](../day/gas.py) have broad even and narrow odd chain indices. For twist 10 or 11 let $t=0,1$. The PCG64DXSM seed is $1650000+10000i+2000[N=128]+200(r_s-30)+100t$ for replicate $i$ in 21–99. At 64/31 the defaults give 1860200, 1860300, 1870200 and 1870300. This matches the corresponding umbrella streams. A different count at the same seed shares a prefix. Never combine overlapping runs as independent data. The script checks seeds and coordinate path digests across the requested cells' T/U/V training records, R0/R1 tests and guide jobs. It checks model hashes and occupations, reversibility, charge movement, cached row identities and reevaluates four draws per chain.

## Estimator

Let $q=|\nabla\log|\psi||^2$ in scaled coordinates, $K=10^6/(2Nr_s^2)$, $T$ the local kinetic energy in µHa/e and $B=T-Kq$. The direct law D is proportional to $\psi^2$. The guide law G multiplies that density by $1+q/(3N)$. Each G average below uses a self-normalized ratio with weights $w=1/(1+q/(3N))$. D uses unit weights. For $h=q/(q+30N)$ the split estimates are

$$
E_P=E_*+\langle(1-h)(E-E_*)\rangle_D+\langle h(E-E_*)\rangle_G,
\quad B_P=\langle(1-h)B\rangle_D+\langle hB\rangle_G.
$$

Fixed rounded centers $E_*$ at densities 30–33 are −31920, −30960, −30060 and −29220 µHa/e for either size. They are based on the approximate direct energies and cancel at population level. At a regular simple node, both $1-h$ and $w$ vanish quadratically. This removes the inverse-square balance pole from both partition contributions. Raw direct B and direct high-gradient B can have infinite variance. Treat their empirical errors as descriptive. Finite self-normalized ratios can be biased.

## Reading the JSON

* `all` and `twists` compare `direct`, `guide`, `partition` and `directMinusGuide` with equal replicate and twist weights. Each `value` is [estimate, delete-chain SE] conditional on the frozen trial. Each job is its own stratum. [stats31](../guide31/stats31.py) supplies initial-monotone lag errors, common block lengths, broad-minus-narrow starts and first-minus-last time halves. `jointCovariance` follows `jointOrder` and includes reuse of the same paths by the partition. `deltaCovariance` follows `fields`.
* `coreE` and `tailE` are the two contributions to $E-E_*$ on either law. Their direct-minus-guide differences equal partition minus guide and direct minus partition, respectively. The same holds for B. `mass` averages $h$. `hardB` and `hardMass` separately apply the indicator $q>30N$. `Zratio` estimates guide over direct normalization as $\langle1+q/(3N)\rangle_D$ or the reciprocal raw guide mean weight. Its direct uncertainty has the same tail concern as B.
* `jobs` reports weight ESS fractions before autocorrelation, energy effective draws per second from ratio influence autocorrelation, charge holds, starts and time splits, lag limits, acceptance and resource use. `qOverC` quantiles are 50, 95, 99, 99.9 and 100 percent. Weight quantiles are 0, 0.1, 5, 50, 95 and 100 percent. `highCounts` counts sampled high-gradient rows per chain. `peaks` records signed maximum absolute influence, zero-based location, shares of squared influence from that draw and all high-gradient rows, and the largest chain variance share.
* A discrepancy confined to direct B tails with compatible partition and guide balances supports a sampling explanation. A persistent core energy offset warrants checking equilibration and implementation on independent paths. The same local evaluator is used throughout. This check alone cannot establish a fluid–crystal energy advantage.
