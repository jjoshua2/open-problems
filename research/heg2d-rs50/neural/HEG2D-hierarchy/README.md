# A compression test for 2D electron gases

**Suspend use of nine earlier energy estimates.** The extended Slater–Jastrow–backflow wavefunctions in [these submission snapshots](pins.json) put enormous weight on configurations missed by ordinary local sampling. This includes the 26-electron neural-backflow checkpoint associated with [PR #15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15). The files here concern wavefunction and sampling quality. They do not establish what any particular external verifier run visited. The original checkpoints are unchanged.

A smooth cap removed the failure in these tests. The [separate study of eight smaller cells](RESPONSE.md) develops a bounded correction for another source of the same problem. **No repaired energy has been certified.** The first priority is to repeat energy measurements from both spread and compact starts, using the repaired wavefunctions.

![Comparison of spread and compressed starts for the original and capped wavefunction](escape.png)

## A probability bound that needs no energy measurement

Use a fundamental box in fractional coordinates and let $p(x)=|\Psi(x)|^2/Z$. The affine compression $T_c x=1/2+c(x-1/2)$, for $0<c<1$, is one-to-one into the box. Define a log ratio that includes the full loss of volume, even the redundant translation of the center of mass.

$$
B_c(x)=2\left(\log|\Psi(T_c x)|-\log|\Psi(x)|\right)+2N\log c.
$$

For any fixed $c$ and $b>0$ the following holds.

$$
\Pr_p(B_c\ge b) \le e^{-b} \int p(T_c x)c^{2N}\,dx \le e^{-b}.
$$

This follows by integrating over the event and changing variables. It needs neither a known normalization nor a derivative of the state. Zero-density points can be ignored. For a scan of 15 fixed contractions, the union bound is $15e^{-b}$, with no independence assumption. The result extends to any injective map with its log absolute Jacobian. It bounds the probability of the **set containing the starting configurations** that meet the threshold. It does not estimate the exact energy or the probability of a particular clustered phase.

For the neural-backflow state at 26 electrons, every one of eight short chains ended with $B_{0.14}>1237$. Even allowing the whole scan, a stationary draw has probability at most $15e^{-1200}$ of exceeding 1200 anywhere in it. This calculation concerns the specified trial state. Finding that metastable samples resemble a physical liquid does not justify using them as equilibrium samples of this state.

## Checkpoints and results

[Metadata and source links](pins.json) pin both the checkpoint and the adapter for each case. We compared the checkpoint SHA-256 digests to the metadata and the Git blobs of the adapters to the referenced source commits. [witness.py](witness.py) checks the local hashes and evaluates the original JAX code in double precision. No submitted code was modified. The labels identify snapshots, irrespective of current PR status.

Each row uses one common scale maximizing the minimum $B_c$ across its starts. The original column rounds that minimum down. The capped column gives the maximum over **all** 15 contractions and starts. These log ratios are dimensionless.

| Electrons | rₛ | State | c | Original minimum | Capped maximum |
|---:|---:|---|---:|---:|---:|
| 21 | 75 | Extended | .16 | 713 | −40.88 |
| 26 | 50 | Extended | .14 | 1,252 | −51.51 |
| 26 | 50 | Neural backflow | .14 | 1,237 | −49.44 |
| 37 | 40 | Extended | .12 | 5,647 | −90.35 |
| 37 | 75 | Neural Jastrow | .14 | 7,633 | −136.93 |
| 42 | 50 | Extended | .12 | 7,515 | −141.89 |
| 42 | 50 | Neural Jastrow | .12 | 7,825 | −146.42 |
| 58 | 50 | Extended | .12 | 18,823 | −267.82 |
| 74 | 50 | Extended | .12 | 30,785 | −449.02 |

At 26 we ran 8 uniform starts for 1,200 local Metropolis proposals each, with Gaussian width 0.009 box lengths. For the remaining rows we used four archived configurations per system, reusing positions across the two 42-electron states. Only the 26-electron rows in this table use fresh chains. The mathematical inequality holds at every point, though the old probes need not be draws from the exact checkpoint.

## A second test from opposite starts

[escape.py](escape.py) uses the neural-backflow state at 26. For each of eight random boxes we also initialized a copy compressed by 0.14. For each state we ran 2,400 local Gaussian proposals per chain and adapted the width separately for the first 1,600. Original and repaired chains use paired random numbers. We monitored the average squared magnitude of the two lowest axial density modes, each divided by $N^2$. A concentrated cluster approaches one. The table averages eight snapshots per chain over the final 800 proposals.

| State | Start | Density power | Mean log amplitude | Acceptance |
|---|---|---:|---:|---:|
| Original | Spread | .00128 | 79.06 | .388 |
| Original | Compressed | .94416 | 1,105.07 | .353 |
| Capped | Spread | .00135 | 78.59 | .402 |
| Capped | Compressed | .00123 | 79.09 | .395 |

Both original groups accepted moves regularly. They stayed in radically different regions. The capped compressed group dispersed. Agreement of these observables is encouraging and leaves open slow modes and other rare configurations. No local energy is inferred from this diagnostic.

## The responsible term and a repair

The original positive log-amplitude term is $W_i=w|F_i|^2/2$ per electron. $F_i$ is the sum of pair backflow displacements. Nearby electrons can add coherently. This can give quadratic growth per electron and cubic growth in the sum. The determinant suppression did not compensate on these examples. The separate external motion correction in [RESPONSE.md](RESPONSE.md) uses a different field.

Keep the determinant coordinates unchanged. For each electron use $v_i=\max(W_i-4,0)$ and

$$
\widetilde W_i=W_i-v_i+\frac{v_i}{\sqrt{1+(v_i/4)^2}}.
$$

The replacement has two continuous derivatives, equals the old term up to 4 and is bounded above by 8. The threshold is an engineering choice. Its value exceeds the largest observed per-electron contribution on the four ordinary probes of each archived baseline. It could still distort other configurations. On the saved probes, simply zeroing the term also eliminated the large positive changes. Include that cheaper control in a future energy comparison.

Use [state_capped.py](state_capped.py) for the physical-coordinate extended states, with build_neural for neural Jastrow. Use [state_capped26.py](state_capped26.py) for the separate 26-electron fractional convention. Its build function wraps the neural-backflow adapter. Its wrap function also accepts the older extended adapter. JAX x64 is required. These alternatives change the state and require new scoring.

## How far the warning extends

- [Expansion](../HEG2D-expansion) had seven apparent wins. Six failed this test, including 58 at rₛ = 30. Only 74 at rₛ = 30 passed this finite screen. The previously unsuccessful 114 at 50 also failed. Hold all seven drafts.
- [Transfer](../HEG2D-transfer) and [density](../HEG2D-density) used affected starting states. Treat their changes as conditional on the sampled region. [Curvature](../HEG2D-curvature) also introduced a separate instability in the outer layer.
- The deeper 26-electron compact and Coulomb 8 adapters did **not** show the same enormous increase on four output-space probes per checkpoint in [audit26.json](audit26.json). Their maps change the wavefunction. Test each separately before relying on it.
- [shapes.py](shapes.py) checks stripes, a half or quarter of the electrons, two clusters and an individual spin sector when present. It counts only compressed coordinates in the Jacobian. No capped baseline or plain small-cell baseline had a positive adjusted ratio in these additional finite checks. Those checks cover the base states only.

## Replay

From this directory with the adjacent research directories present, use Python 3.12, NumPy, SciPy, CPU JAX with x64, Numba, Matplotlib and g++. The first group needs only NumPy and SciPy. No network, GPU or training is required.

~~~bash
source env.sh
sha256sum -c --quiet SHA256SUMS
sha256sum -c first.sha256 second.sha256
python bounds.py
python lock.py
python transfer.py
python results.py
python split_effect.py
~~~

To repeat the diagnostics and independent checks, use the following commands. The archive contains the original outputs. The scripts check them by default. Use --write in a disposable copy to keep regenerated results if hardware or numerical libraries change stochastic paths. Near singular determinants can affect the last digits. Among the 14 baseline checks, the largest absolute JAX versus complex plane-wave log difference was 0.000172, on a highly compressed 74-electron sample.

~~~bash
bash compile.sh
python audit.py
python verify_base.py
python witness.py
python escape.py
python shapes.py
python audit26.py
python cluster.py
python check_state.py
python check_units.py
python plot.py
~~~

The [response study](RESPONSE.md) documents sampling and data regeneration. The code and checkpoints follow the [Apache 2.0 license](../../LICENSE). The unmodified state_ext.py is from [the extended SJB source](https://github.com/jjoshua2/open-problems/blob/1d810b22e480b9a8439897133b33572df4f39a21/qmbl-heg2d-sjb/state_ext.py). See also the [transfer study](../HEG2D-transfer) for provenance of shared implementations.
