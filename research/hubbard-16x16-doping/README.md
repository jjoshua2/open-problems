# 16x16 between 1/8 and 1/6 holes, U = 8

Cells `Hubbard/square_256_P_{106,108,109,110,111}_8` and `Hubbard/square_256_PA_107_8`, listed by VAFQMC, claim X-hubbard-16x16-filling. Question: from which filling on are stripes the lower order, and does the state without stripes go below the listed values? **Paused on 2026-12-31 at 00:25 UTC until Tuesday, January 5.** Forecast F20 is in `../hubbard-backflow/FORECASTS.md`.

Route: a state without stripes (weak d-wave pairs, table period `lam` = 2, which fits 12 and 16) is trained on 12x12 with 60+60 electrons at U = 8, its tables and pair function go to 16x16 at another number of electrons (`pcarry.py`), and the two-body response is fitted there. `nel` in `ns_start.py` is the total number of electrons, in `job.sh` the number per spin. Build: `bash build.sh hubbf pbf tbf cbf ppf prf ext`.

Own sampling so far, energy per site:

| state | samples | energy |
|---|---|---|
| 12x12, 60+60, start / after 5 / after 10 steps (128 or 256 chains) | 512 / 5,120 / 5,120 | -0.82591(77) / -0.82775(27) / -0.82715(25) |
| 16x16, 106+106, start | 256 | -0.83177(88) |
| 16x16, 106+106, carried from step 10 | 2,048 | -0.83363 |
| the same with the response, free fit (66 numbers, regulator 1), held out | 2,048 | gain 0.0028(2), so about -0.8364 |
| the same with the 12x12 response of 63+63 electrons times one number, held out | 2,048 | gain 0.0027(2); the best factor hit the end of its range, 2.5 |
| listed | | -0.837877(58) |

So 106 stands about 0.0015 above the listed value, one rough fit in. Nothing is decided on stripes yet.

**Idea to test next.** The response is a sum over the cell, 1 + u, and the spread of u grows with the cell: about 0.45 here, so roughly a fifth of the gain is lost (*estimate*, 1 / (1 + var u)). exp(u) would not lose it, but u diverges at the nodes of the pair state. A bounded factor keeps the good part: psi = psi0 (1 + u) (1 + a u^2 / (1 + u^2 / k)). In the verifier it costs nothing. `ext.py` and `ext.cpp` collect psi0 and u on all neighbours of a sample, which is what a fit of a and k needs. **`ext.cpp` is not tested:** its first run disagreed with the sampler's local energy (the third number it prints must be about 1e-9), because `prepare` already contains exp(dj). That factor is now taken out, and the corrected file has not been run. A slow Python version of the same sum agreed to 1e-11 on 16 samples.

Next steps: (1) run `ext.py d/n106_k_t8u_r2.npz 128 3 10 3 out.npz`, check, then fit a and k; (2) 10 to 20 training steps on 16x16 and a second fit, 24 x 128 samples each; (3) `job.sh` for 108 to 111, on GitHub through `hubbard-16x16-doping.yml` (one job per line `name command` in a file `start`, not run yet); (4) stripes 8 apart from `/mnt/project-files/hubbard-wide/q16x16.npz` with the same fits; (5) verifier runs.

States: `/mnt/project-files/hubbard-order/u8-16x16-doping/` (`s8_0.05_t8u` start and `t8s_10` trained on 12x12; `n106_s` start, `n106_c` carried, `n106_k_t8u_r2` and `n106_r1_1` with the response).
