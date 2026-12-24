# 32-site antiperiodic Hubbard-Holstein: electronic warm start

Research continuation of `qmbl_hubbard_holstein_ap`. Same QMBL instance `HubbardHolstein/chain_32_A_e32_U1_w5_g2.23607`: L=32, N_up=N_dn=16, U=1, ω=5, g=2.2360679775, t=1, antiperiodic seam (closing hopping +1 rather than −1). Uniform displacement and subsequent occupation-conditioned Lang–Firsov displacement are exact changes of oscillator basis. The finite local phonon cap and finite electronic/MPS bond dimension are variational truncations, not exact solutions. Compare to earlier deterministic MPS value −2.369842816623366/site, not to a claimed exact ground; the DMET published −2.408/site is a nonvariational approximation.

## Warm initialization and grouped super-sites

After the density-one displacement and conditional shift α, projecting onto every oscillator vacuum yields the effective Hubbard model
U_eff=U+2(ωα²−2gα), t_eff=t exp(−α²), plus constant −Lg²/ω at half filling. For full shift α=g/ω, U_eff≈−1, t_eff≈.818730753. The electronic MPS is variationally optimized first with only four local states, fixed spin/charge sector and the AP hopping sign on the same physical lattice. It is canonicalized, with charge basis retained; each local electron B tensor is combined exactly with a phonon-vacuum vector, preserving all Schmidt singular values. Electron+phonon local states are grouped into a single supersite (dimension 4(Nmax+1)), which avoids rank limitations across an unphysical internal electron/oscillator cut and allows two-site DMRG to optimize neighboring physical cells together. The grouped Hamiltonian is built from the same projected full transformed MPO. The warm product-state expectation must equal the corresponding electron-only energy to 10^-8 total before optimization.

After each final grouped DMRG stage, canonicalize MPS and measure normalized grouped MPO energy. Use a copy, split the grouped sites with sufficiently large internal χ and cutoff ≤1e−14, require splitting truncation error <1e−12, then evaluate ungrouped MPO and independently sum all onsite, density-coupling and dressed directed hopping expectations (explicit AP seam, JW signs). All three must agree to 10^-7 total and measured particle numbers must be 16+16. No sampler or estimated energy is used. The finite MPS produces a valid variational energy, not a rigorous interval-arithmetic bound.

## Small exact controls and physical shift selection

4-site test with full displacement and local cap1 reconstructs electronic vacuum E=−9.712619250354575, then reaches E=−9.992573329584017, matching independently constructed projected exact diagonalization from prior lane (−9.992573329584020). Grouped and split contractions agree to ~1e−15 and no splitting truncation. At cap1, fractional displacements α/(g/ω)=0.5,0.75,1 give per-site energy −2.50062234,−2.50149062,−2.49814333 respectively. At cap2 the same shifts give −2.50448248,−2.50443214,−2.50411443; corresponding optimized local subspaces differ because basis displacement and truncation do not commute. Thus partial dressing is favored and enlarging phonon cap gains further energy. These are small-cell physics screens, not proofs of the optimal 32-site choice.

`warm_lf_folded.py` and `lf_dmrg_folded.py` implement a further validated physical MPS ordering [0,1,L−1,2,L−2,...], so all original nearest-neighbor ring couplings span at most two physical supersite distances. This retains the same particle ordering signs via TeNPy JW machinery, and the independent local-term sum maps physical sites explicitly to MPS positions. The 4-site folded control matched exact cap1 E to <1e−14. No large folded run was started in this iteration.

## Replay

Python 3.12, NumPy/SciPy and physics-tenpy==1.1.1, CPU. This directory's `lf_dmrg.py` defines independent bare Hamiltonian and projected displacement matrix elements; warm scripts call them. All runs have separate logs and JSON, no public writes.
```
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python warm_lf.py --L 4 --nmax 1 --echi 32 --esweeps 4 --chi 64 --sweeps 5
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python warm_lf.py --L 32 --nmax 1 --echi 64 128 256 512 --esweeps 6 --chi 256 512 --sweeps 6 --out warm32_nmax1.json
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python warm_lf_checkpoint.py --L 32 --nmax 2 --echi 64 128 256 --esweeps 5 --chi 128 256 --sweeps 6 --fraction 0.5 --out warm32_nmax2_f0.5.json --checkpoint-prefix warm32_nmax2_f0.5
```
Checkpoint-prefix saves local TeNPy HDF5 electronic and grouped MPS snapshots when requested; no checkpoint is required for deterministic regeneration. The DMRG max truncation tolerance 0.01 is exploratory and explicitly recorded; measured per-stage truncation is reported in result JSON.

## Actual 32-site results and recovery

The initial electron-only full-displacement arm reached χ512 at vacuum E=-2.314961534109537/site, and the half-displacement arm reached χ256 at vacuum E=-2.341784635783423/site. Both independently verified exact electron⊗oscillator-vacuum embedding (MPO/term-sum agreements ~1e-13 total, split loss ~1e-29, N_up=N_dn=16). The generic grouped finite lattice triggered TeNPy's default `max_N_sites_per_ring=18` complexity heuristic because grouping reports all 32 supersites as one artificial ring. This was not a physical or numerical check failure. The logs `warm32_nmax1_ring_guard_stop.log`, `warm32_nmax2_f0.5_ring_guard_stop.log` preserve that stop. Corrected resume scripts bound the permitted grouped size to 64 explicitly and use the saved half-displacement electron MPS; no repeat electronic optimization. Full α was not rerun.

Reproduce final arms after generating the half-displacement electronic checkpoint using the current `warm_lf_checkpoint.py` command above (its grouped stage now runs with the explicit guard). Alternatively, when the saved electron HDF5 is present, the actual resumed runs are:
```
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python warm_lf_checkpoint.py --L 32 --nmax 2 --chi 256 --sweeps 7 --fraction 0.5 --load-electron warm32_nmax2_f0.5_electron.h5 --out warm32_nmax2_f0.5_resumed.json --checkpoint-prefix warm32_nmax2_f0.5
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python warm_lf_interleaved.py --L 32 --nmax 2 --chi 128 256 --sweeps 5 --fraction 0.5 --load-electron warm32_nmax2_f0.5_electron.h5 --out warm32_nmax2_f0.5_interleaved.json --checkpoint-prefix warm32_nmax2_f0.5_interleaved
```

The interleaved route uses the identical exact embedded vacuum, splits the grouped sites with no meaningful loss, then operates on lower-dimensional separate electron/oscillator sites. Small cap2 control verifies grouped and interleaved routes reproduce the same fully converged energy.

Final verified normalized 32-site determinate contraction:

| State | E total | E/site | Final truncation weight | Optimization wall after seed |
|---|---:|---:|---:|---:|
| Earlier full-displacement cap1 interleaved χ128 | −75.83497013194771 | −2.369842816623366 | 1.63e−4 | 69s (prior lane) |
| Half-displacement cap2 interleaved χ128 warm | −76.13541359431079 | −2.379231674822212 | 1.3164e−4 | 64.0s |
| Half-displacement cap2 interleaved χ256 warm | −76.21666846897395 | −2.381770889655436 | 4.342e−5 | 173.7s cumulative |
| Half-displacement cap2 grouped χ256 warm | −76.22577342926985 | **−2.382055419664683** | 3.7477e−4 | 347.9s |

Every final independent direct term sum agrees with the corresponding normalized MPO to ≤3e−13 total, and N_up=N_dn=16 to roundoff. The grouped winner additionally has exactly zero reported split truncation and matching grouped/ungrouped MPO. It improves the old MPS by 0.01221260304/site (0.515% in absolute energy). The interleaved sequence is only 0.00028453/site behind at nearly half the optimization time from the same seed. This is a stage-boundary cost comparison, not a precisely matched time experiment. The DMET approximate value −2.408 remains below these variational values; we do not claim to beat or certify it.

Checkpoint diagnostic interleaved χ256: average displaced phonon number .00780081/site, top retained n=2 probability .00040042/site. The latter is not a rigorous omitted-weight or energy error bound, but suggests local cap2 captures the most relevant oscillator correlations and further progress should target bond dimension and physical ordering. The residual coupling contributes −.13379741/site; phonons cost +.03900405; kinetic −1.14480594; effective interaction −.14217159; uniform shift −1.00000000. Summing gives −2.38177088965543/site, identical to MPO. Diagnostic can be repeated on the local HDF5 using `inspect_warm_state.py`.

All optimization jobs completed. The best grouped and faster interleaved checkpoints are local HDF5 only; no public changes have been made. The candidate is a finite-bond variational state, not a certified lower bound or a numerical exact projected-space ground state.

## Bounded folded-ring ordering pilot (32 sites)

The same physical AP ring was reordered along the MPS as [0,1,31,2,30,...], so physical neighboring electron-phonon cells span at most two MPS cells. This is only a representation change; all hopping signs and fermionic Jordan-Wigner strings remain physical. The small L4 cap1 exact-space control matched independent ED within 1e-14. The L32 cap2 half-displacement pilot rebuilt a cheap effective electronic seed (chi64/128, 4 configured sweeps each, 48.91s total) rather than converting the old ordering. The exact vacuum embedding matched grouped MPO, ungrouped MPO and term-sum within 4e-14. Independent normalized outcomes:

| Folded interleaved | E/site | E total | optimization stage seconds | truncation |
|---|---:|---:|---:|---:|
| chi128 | -2.3776396123729153 | -76.08446759593329 | 47.42 | 1.898e-4 |
| chi256 | -2.3814011357089218 | -76.20483634268550 | 84.48 | 5.470e-5 |

MPO/direct term sum agreement <=2.9e-13 total, N_up=N_dn=16. The final folded value is weaker than our ordinary interleaved and grouped values by 0.00036975/site and 0.00065428/site, respectively. This cheaper pilot uses fewer sweeps and lower seed bond dimension, so it is not a controlled ordering-only comparison and does not establish a speed advantage. No better record resulted; no further optimization was launched. Reproduce with:

```
PYTHONPATH=../qmbl_hubbard_cert/deps timeout 300 python -u warm_lf_folded_interleaved.py --L 32 --nmax 2 --fraction 0.5 --echi 64 128 --esweeps 4 --chi 128 256 --sweeps 4 --out warm32_folded_interleaved.json --checkpoint-prefix warm32_folded_interleaved
```

## Final ordinary-interleaved chi384 continuation

The actual chi256 ordinary-interleaved checkpoint was reloaded directly, with no electronic restart, no changes to displacement/basis/ordering. The starting independent energy reproduced to 2.2e-13 total. Four sweeps (configured max_sweeps=3, TenPy does initial sweep before check) yielded E=-76.23694450688436 total, **-2.382404515840136/site** (109.35s; max truncation 2.1617e-5). Normalized MPO and independent term sum agree to ~5e-14; N_up=N_dn=16. This lowers the same interleaved chi256 state by 0.000633626185/site (5.79e-6/site/sec) and the previous best grouped chi256 by 0.000349096175/site (3.19e-6/site/sec). It is still above approximate DMET -2.408 by 0.0255955/site. This is a finite-bond variational result without a lower bound; the calculation demonstrates diminishing improvements with increased bond dimension. No further optimization launched.

```
PYTHONPATH=../qmbl_hubbard_cert/deps timeout 290 python -u resume_interleaved.py --load warm32_nmax2_f0.5_interleaved_chi256.h5 --chi 384 --sweeps 3 --prefix warm32_interleaved_resume384
```
