**Title:** Run the burn-in sweeps with NetKet < 3.23.0 (fixes #2)

**Before:** the 256 burn-in sweeps of a fermion score are 1 sweep, and the 4,096 of a spin score are 16, while the log says `burn-in 256/256`. NetKet 3.22.4's `MCState.sample` ignores its `n_discard_per_chain` argument when the state was built with 0, as reported in #2.

**After:** the sweeps are run. They are drawn and dropped, which works with any NetKet version, so `requirements.txt` stays as it is. NetKet fixed the argument in 3.23.0 (netket/netket#2292).

**Why it matters for energies:** the skipped burn-in can make an energy too low, not only fail a gate. Random configurations can have local energies far below the state's own. A Slater determinant on 6x6 Hubbard has an exactly known energy, -0.414073 per site:

| | seed 1 | seed 2 |
|---|---|---|
| main, full budget | -0.4181(10), 4.1 sigma low, fails thermalisation | -0.4179(10), 3.7 sigma low, fails thermalisation |
| this branch, full budget | -0.4150(9), all gates pass | -0.4144(10), all gates pass |

The same shows on a real entry. open-problems#138 (Hubbard 8x48, U = 8) gives -0.64336(10) and fails thermalisation (Geweke z -7.5) at full budget on main. With the burn-in run, two seeds give -0.64306(9) and -0.64323(9), the second sampler gives -0.64320(9), and all three qualify. A separate sampler gives -0.64309(4).

**Test:** `test_burn_in_runs` counts the sampler's calls of log psi in `score.collect_adaptive` and `measure.collect`. It fails on main (158 calls for 576 proposals) and passes here. All 11 tests of `tests/test_score.py` pass with NetKet 3.22.4.

**Not affected:** the electron gas and hydrogen in continuous space, which have their own burn-in loop, and MPS files.

**Spin burn-in, second commit:** 4,096 sweeps were never run, and running them would take 16 times today's sampling. Neural states with 144 sites already take 0.5 to 3.5 hours per score, so they would pass the 4-hour cap. This sets 256, as many sweeps as are measured. An entry that qualifies today still does: our J1-J2 6x6 state (J2 = 0.35, seed 1) gives -0.54345(6) on main and -0.54340(6) with 256. Please drop that commit if you prefer another number.

**For you to decide:** whether to repeat measurements already made through NetKet, which used the short burn-in. The version number is unchanged here.

Prepared by an AI system (Claude) for jjoshua2.
