# Forecasts written before the test data were opened

## F1. The short formula for the local field at U = 12 and U = 16 (2026-12-23, 20:22 UTC)

`project.py ... exit1` replaces the 1,016 numbers of the tables `f0`, `fm` and `ja` by 11. The one environment term in the field is

    log D(site holding the opposite spin) = const(own state) + g * n_open,      n_open = neighbours without an electron of the passing spin

**Reasoning.** An electron passing through a site that already holds the opposite spin makes a virtual double occupation. Its amplitude is about t / (U - kappa n_open): every open neighbour lets it leave again and lowers its energy. Expanding the logarithm gives g = kappa / U, and a constant that falls by ln(U'/U).

**Fitted at U = 8** on `a16_U8_all_terms.npz`: opposite - empty = -2.052, double - same = -1.574, g = 0.1406, so kappa = 1.12 t. (6x32: g = 0.1347.)

**Forecast for the retrained tables, no new number:**

| U | opposite - empty | double - same | g |
|---|---|---|---|
| 8 (fit) | -2.052 | -1.574 | 0.1406 |
| 12 | -2.458 | -1.979 | 0.0937 |
| 16 | -2.746 | -2.267 | 0.0703 |

Success: every entry within 15%, and closer than leaving the U = 8 value unchanged. Test data: `a16_U12_trained.npz` and `a16_U16_trained.npz` of the thread "Test Hubbard state at other couplings". The U = 12 file appeared in the shared folder while this was being written; it was not opened, and nothing about its tables was known, before this file was committed.

**Outcome of F1 at U = 12 (opened after commit d61fe5e): failed.** g went up, not down: 0.2170 against a forecast of 0.0937. Opposite - empty stayed at -2.047 (forecast -2.458). Double - same went to -1.911 (forecast -1.979, within 4%). The kappa / U reasoning is wrong for the learned gate.

## F2. Relief per open neighbour at U = 16

After the fact, the two values of g fit a line through zero: 0.1406 / 8 = 0.0176 and 0.2170 / 12 = 0.0181. Forecast for `a16_U16_trained.npz` (not in the shared folder when this was written): g = 0.285, success within 15%. Unchanged from U = 12 would be 0.217.

## F3. The spin profile from the charge profile, one number

A site's moment follows the average moment of its four neighbours, as in a classical magnet diluted by the holes (`molecular.py`):

    2 M_i / (n_i - 2 D_i) = tanh( K n_i <M>_nn ),      M = 0 at the wall by symmetry

n_i is the density, D_i the double occupancy, <M>_nn the mean staggered moment of the four neighbours. **K = 3.316 fitted on 6x16 and 6x32, U = 8, 1/8 holes**, rms 1.7% of the mean moment. Without the factor n_i the best fit is 9.4%.

**Forecast:** with the same K and the measured n_i and D_i, the rule gives M_i within 10% rms on states not used in the fit, with no refit:
- a) U = 12, 6x16, 1/8 holes (`a16_U12_trained.npz`; its tables were opened for F1, its order was not measured),
- b) 1/12 holes, 6x24, charge period 12 (to be trained here),
- c) 1/6 holes, 6x12, charge period 6 (to be trained here),
- d) 1/8 holes, 6x16, charge period 4 (in training).

Null model: the U = 8, period-8 profile as a sine of the new period with the same amplitude. The rule has to beat it.

**Outcome of F3a (U = 12): failed.** The rule misses by 14.9% rms, above the 10% limit, and the U = 8 profile left unchanged does better (about 3%). The shape is right (refitting gives K = 3.131 and 2.4% rms), but K depends on U.

## F4. The same rule with the field in units of the mean local moment

    2 M_i / s_i = tanh( k n_i <M>_nn / s_mean ),      s_i = n_i - 2 D_i,  s_mean = its average over the cell

Found after seeing U = 12, where it needs no refit: k = 2.61 fits U = 8 and U = 12 together. **Forecast with k = 2.61 for F3 b, c and d** (none of these states existed when this was written) **and for U = 16**: M_i within 10% rms, and closer than the null model. F3 with K = 3.316 is scored on b, c and d as well.

Also for F4, e) half filling on 6x16, plain antiferromagnet, to be trained here with the same tables as the start: with double occupancy near 0.054 the rule gives a uniform M = 0.335 in this kind of state (AFQMC for the exact ground state is about 0.28, so this also shows how much the states overstate the moment).

**Outcomes so far (k = 2.61 and K = 3.316 fixed, rms relative to the rms moment):**

| test | F3 | F4 | null (sine, same amplitude) |
|---|---|---|---|
| c) 1/6 holes, 6x12, period 6 | 25.6%, failed | 10.6%, just missed | 72% |
| d) 1/8 holes, 6x16, period 4 | 46%, failed | 47%, failed | 84% |
| 16x32, period 8 (carried-over tables, so a weak test; not forecast) | | 4.9% | 4% |

Refitting k gives 2.58 and 2.70: k itself moves by 4% or less, but near the threshold where the order disappears a small change in k is a large change in M.

## F5. The same rule read locally

Given the measured neighbours as well, M_i = (s_i / 2) tanh(2.61 n_i <M>_nn / s_mean). This doesn't amplify errors in k. Written before the 1/12-hole, half-filled, no-stripe and U = 16 states were measured: within 10% rms on each.

**Outcome of F4b (1/12 holes, 6x24, period 12): failed.** 27.4% rms (F3: 36.4%), past the 25% failure mark, and the null model does better (12.5%). Best k there is 2.37.

**Outcome of F5 at 1/12 holes: 7.8%, inside the limit, but it proves little.** M_i = 1.04 <M>_nn, which only says that the profile is smooth, does about as well over all states (`localnull.py`: 4.0% against 3.7% on unseen states). **The moment rule is not a law.** It describes the shape for well-developed stripes at 1/8 holes.

## F6. Charge follows the square of the spin order

First harmonics at 1/8 holes, period 8, U = 8: charge = 0.80 spin^2, within about 10%, for four published methods whose charge waves differ by a factor 4.6, and for our states. Seen after the fact. **Forecast** for the state started from a middle-sized stripe field (`runs/s_mid.npz`, not trained yet), at whatever order it has reached: charge / spin^2 between 0.64 and 0.96.

**Outcome of F6: failed.** The middle start had charge / spin^2 = 1.12 after 100 steps (forecast 0.64 to 0.96). It was still far from converged, but the forecast was for "whatever order it has reached".

**Outcome of F4e (half filling): inside the limit.** M = 0.319(2) against 0.334 from the rule with the measured double occupancy 0.0582, 4.7% off. F5 there: 2%.

**Outcomes at U = 6, 16 and 20 (2026-12-24, states of the coupling thread, opened after F7 was committed), k = 2.61 fixed, rms relative to the rms moment:**

| U | F4 | F5 | null (sine, same amplitude) |
|---|---|---|---|
| 6 | 4.3%, inside the limit but no better than the null | 1.1% | 4.5% |
| 16 | 5.1%, **passed** | 1.6% | 7.7% |
| 20 | 6.4%, **passed** | 2.1% | 8.2% |

So at 1/8 holes with period 8 one number describes the moments from U = 6 to U = 20. The failures at other fillings and periods stand.

**Outcome of F2 (U = 16): failed.** g = 0.230, 19% below the forecast of 0.285 (limit 15%).

## F7. Relief per open neighbour at U = 6 and U = 20

Written on 2026-12-24 after the coupling thread announced trained states for U = 6, 16 and 20 and before any of them was opened here; it also said that its U = 12 state was "halfway between the U = 8 and U = 16 states" in some setting, which was read but not used. The line through zero of F2, g = 0.0178 U, gives **g = 0.107 at U = 6 and 0.357 at U = 20**, within 15% each. If g instead levels off with U, U = 20 comes out low and U = 6 high. F4 and F5 are scored on U = 6 and 20 with the same limits as on U = 16.

**Outcome of F7.** U = 6: g = 0.104 against 0.107, **passed**. U = 20: g = 0.222 against 0.357, **failed**. The strength grows in proportion to U up to about U = 12 (0.104, 0.141 to 0.161, 0.217 at U = 6, 8, 12) and then stays at 0.22 to 0.23. At U = 8 the two trainings we have give 0.141 and 0.161, so single values are uncertain by about 15%.

## F8. The local-energy factor on a doped Hubbard state (12x12, 1/6 holes, U = 10)

Written on 2026-12-24 before any direct sampling of the multiplied state. Host: the unpaired stripe state trained for 150 more steps (`s12b_U10`), training average -0.76197. Reweighting 512 of its samples at t = 0.06 (q = 469, m = -0.7620 per site) forecasts a gain of 0.0034(7) on those samples. **Forecast for direct sampling: -0.7646(6) per site**, failure outside two standard errors. Listed value: -0.76179.

## F9. The same at U = 15

Written on 2026-12-24 before any direct sampling of the multiplied state. Host: `s12b_U15`, trained for up to 150 more steps, last training averages about -0.6662. Reweighting 512 of its samples at t = 0.05 (q = 399, m = -0.6663 per site) gives a gain of 0.0029(8). **Forecast for direct sampling: -0.6691(8) per site**, failure outside two standard errors. Listed value: -0.66690.

**Outcome of F8: passed.** 6,144 direct samples give -0.76525(27), 0.0007 below the forecast of -0.7646(6) and 0.0035 below the listed value. One sample next to a node of the wave function has a local energy of -1.49 per site; it is a true value (the parent's energy there is reproduced from its moves) and stays in the average. Without it the mean would be -0.7651.

**Outcome of F9: passed.** 2,304 direct samples give -0.66886(22), against the forecast of -0.6691(8), 0.0020 below the listed value. 6,144 samples were planned; I stopped earlier to free the CPU for the official score, which draws its own samples.

## F10. The two-body response on the 12x12 states

Written on 2026-12-24 before any sampling of the corrected states. A linear fit of 198 coefficients (N-04, code of the wide-cells thread) on 8,192 samples of each stripe state, regulator 0.3, gains 0.0025(1) at U = 10 and 0.0026(4) at U = 15 on held-out chains; the states themselves have -0.76243(16) and -0.66630(21) on those samples. **Forecast for direct sampling: -0.7649(3) at U = 10 and -0.6689(5) at U = 15.** Both held-out gains are below the 0.003 that the claim set as the limit for success, so the response alone is not expected to beat the states with the local-energy factor.

**Outcome of F10: passed.** 5,120 direct samples each: -0.76465(16) at U = 10 and -0.66879(25) at U = 15. As expected, that ties with the local-energy factor.

## F11. A second fit of the response

Written on 2026-12-24 before sampling the refitted states. A second linear fit on those samples (326 coefficients, the two hop directions separate, regulator 0.3) gains 0.0005(1) at U = 10 and 0.0001(1) at U = 15 on held-out chains. **Forecast: -0.7651(2) at U = 10 and -0.6689(3) at U = 15.**

**Outcome of F11 at U = 10: passed.** The official verifier gives -0.765174(79) from 32,768 samples, 0.00054 (5 combined standard errors) below the state with the local-energy factor, -0.764632(72). U = 15 was not run: the expected difference from the factor state, 0.0003 at most, is not above 3 standard errors at an affordable length.

## F12. The two-body response on the 288-site cell, U = 6

Written on 2026-12-24 before any sampling of the corrected state. The cell is the tilted square of `research/hubbard-tilted/`, 120+120 electrons. The start is the 12x12 stripe state of the wide-cells thread, carried over and not trained on this cell: -0.92594(13) on 5,120 samples. The response coefficients fitted on 12x12, times one number (0.84), gain 0.0026(2) on held-out chains, as much as a free fit of 198 coefficients (0.0025(1)). **Forecast for direct sampling: -0.9286(2) per site.** Listed value: -0.91859.

**Outcome of F12: passed.** 3,840 direct samples give -0.92859(12). A second fit on them gains nothing on held-out chains (198 and 326 coefficients), unlike on 12x12, so the coefficients of 12x12 are kept.

## F13. The same at U = 4

Written on 2026-12-24 before any sampling of the corrected state. The start is the 12x12 state without stripes of the wide-cells thread (weak d-wave pairs), carried to the 288 sites with its pair function: -1.07553 on 3,072 samples. Its 12x12 response coefficients times 0.90 gain 0.0025(3) there. **Forecast for the verifier: -1.0780(3) per site.** Listed value: -1.07256.

**Outcome of F13: passed.** -1.077835(70) per site from the verifier with the patch for this cell, 8,192 samples, qualified.

## F14. The same at U = 2

Written on 2026-12-24 before any sampling of the corrected state. Start: the 12x12 state without stripes of the wide-cells thread, carried over, -1.29693(7) on 3,072 samples. Its response coefficients times 0.92 gain 0.00086(5). **Forecast for the verifier: -1.2978(1) per site.** Listed value: -1.29563.

**Outcome of F14: passed.** -1.297741(29) per site from the verifier with the patch, 8,192 samples, qualified.

## F15. Stripes or none at U = 6, equally trained on 12x12

Written on 2026-12-24 with the start of the state without stripes known (-0.9270(8) on 256 samples, tables of the striped state and a weak d-wave field) and before its training. On 12x12 with 60+60 electrons the state without stripes lies 0.0010(1) below the striped one at U = 2 and 0.0014(1) below at U = 4, both with the response. Exchange, which pays for stripes, grows with U. **Forecast: at U = 6 the two states, trained and corrected alike, differ by less than 0.001 per site; the stripes set in between U = 5 and 8.** The striped state with its first response fit has -0.9286(2).

F15, step 1 (2026-12-24 22:05 UTC): the state without stripes, 20 training steps, has -0.92551(19) on 5,120 samples; its first response fit gains 0.0037(3) on held-out chains (stripes: -0.9260(2), then -0.9286(2)). Expected for its corrected state in direct sampling: -0.9292(4).

**Outcome of F15: passed, with the sign open to the last.** 5,120 direct samples of the corrected state without stripes give -0.92942(17), 0.0008(3) below the stripe at the same stage. A second fit gains 0.0004(1) more on held-out chains. At 1/6 holes on 12x12 the order without stripes is therefore lowest at U = 2, 4 and 6.

With the second fit the state has -0.929887(74) in the official verifier (run by the wide-cells thread), 0.0007(1) below the striped one at the same stage, -0.929155(63).

## F16. 288 sites, U = 6, without stripes

Written on 2026-12-24 (23:00 UTC) before any sampling of the corrected state. The state of F15 carried to the 288 sites has -0.92540(19) on 3,072 samples, its response coefficients (second fit) times 0.84 gain 0.0036(2). **Forecast for the verifier: -0.9290(3) per site**, against -0.92859(12) for the striped state of F12. Listed value: -0.91859.

**Outcome of F16: passed.** -0.928890(100) per site from the verifier with the patch, 8,192 samples, qualified.

## F17. Stripes or none at U = 10 on 12x12

Written on 2026-12-24 (23:05 UTC) before any run. The state without stripes, minus the stripe, both corrected: -0.0010(1), -0.0014(1), -0.0008(3) at U = 2, 4, 6. At U = 10 its training had stopped 0.002 above the stripe, without the response, and the response favoured the state without stripes by 0.0011 at U = 6. **Forecast: at U = 10 it ends 0.000 to 0.002 above the stripe, so stripes set in between U = 6 and 10.** To compare with: the stripe has -0.76243(16) before the response, -0.76465(16) after the first fit, -0.765174(79) after the second. Same number of samples for each fit (8,192 for the parent there, 5,120 here).

F17, steps (2026-12-30): the state without stripes, 30 training steps, has -0.76109 on 5,120 samples (stripe: -0.76243(16)); the first response fit gains 0.0043(3) on held-out chains (stripe: 0.0022) and gives -0.76500(15) on 10,240 direct samples; the second fit (326 coefficients) gains 0.0005(1).

**Outcome of F17: failed.** 10,240 fresh direct samples of the state after its second fit give -0.76582(17), 0.0006(2) below the stripe at the same stage (-0.765174(79)). The second fit used 10,240 samples here and 5,120 for the stripe. At 1/6 holes on 12x12 no stripes is therefore lowest at U = 2, 4, 6 and 10, and the response brings twice as much without stripes as with them.

F17, verifier (research 2.10.0, first sampler, 131,072 samples): -0.765554(50), qualified. The lead over the stripe is 0.00038(9), smaller than the 0.0006(2) of our own sampling.

## F18. Stripes or none at 1/8 holes, U = 8 on 12x12

Written on 2026-12-30 (04:50 UTC) before any training. 63+63 electrons. Starts without stripes, tables of the striped state and a d-wave field with a small on-site part, 256 samples each, no training: -0.7455(13), -0.7494(16), -0.7522(14) and -0.7438(13) at fields 0.03, 0.05, 0.1 and 0.2. The striped state (6 apart, weak d-wave pairs, wide-cells thread) has -0.7543(2) trained, -0.7572(2) after the first response fit, -0.7578(2) after the second and -0.758252(97) in the official verifier after the third. The best start is thus only 0.002 above the trained stripe, stripes 6 apart are too close for 1/8 holes (8 fits), and the response has favoured the state without stripes by about 0.001. **Forecast: with the same fits the state without stripes ends within 0.001 of the striped one, more likely above it than below.**

**Outcome of F18: passed.** Trained for 30 steps the state without stripes has -0.75217 on 5,120 samples (stripe -0.7543(2)); after the first response fit -0.75647(22) (stripe -0.7572(2)); after the second -0.75708(22) (stripe -0.7578(2)), 5,120 direct samples each. The stripe stays 0.0007(3) lower. A third fit gains nothing on held-out chains here, on the stripe it gave the final -0.758252(97). At 1/8 holes and U = 8 stripes with weak pairs are the lowest order we have on this cell.

## F19. Stripes or none at 1/6 holes, U = 15 on 12x12

Written on 2026-12-30 (06:35 UTC) before any training. 60+60 electrons. The stripe has -0.66630(21) trained and -0.66879(25) after the first response fit; its second fit gains nothing measurable. A start without stripes from the tables of that stripe is far above, -0.6502(12), so the run starts instead from the state without stripes trained at U = 10 (F17), with U set to 15. The gap before the response has grown with U (0.0005 at U = 6, 0.0013 at U = 10) and the response gave back 0.0011 and 0.0021 of it. **Forecast: at the same stage the two orders end within 0.001 of each other, the stripe more likely the lower one.**

**Outcome of F19: failed.** After 40 training steps the state without stripes has -0.66612 on 5,120 samples, level with the stripe before the response. The first fit gains 0.0039(4) on held-out chains and gives -0.66992(26) on 5,120 direct samples, 0.0011(4) below the stripe at the same stage. After a second fit (326 coefficients, regulator 1) 10,240 fresh samples give -0.66972(17): the gain of 0.0005 on held-out chains did not show up in direct sampling. Against the verified stripe state with the energy factor, -0.66863(12), the difference is -0.0011(2). At 1/6 holes on 12x12 no stripes is lowest at every U tried, 2 to 15.

F19, verifier (same run length): -0.669926(48), qualified, 0.0013(1) below the stripe state with the energy factor. A second, independent sampler gives -0.669971(49); the two agree to 0.65 standard errors (mean -0.669948(34)) and the pair passes, with a tail warning on both.

F18, a second start (2026-12-30): the tables of the state without stripes trained at U = 10 instead of those of the U = 8 stripe, same field, U set to 8. After 10 and 15 steps -0.7521(3), the same plateau as before (-0.7522), so the run was stopped there. The result of F18 does not hang on the start.

## F20. No stripes on 16x16, U = 8, between 13 and 17% holes

Written on 2026-12-31 (00:15 UTC), before the 12x12 parent is trained and before any sampling on 16x16. The state without stripes is trained on 12x12 with 60+60 electrons at U = 8 (its untrained start has -0.82591(77)), its tables and pair function go to 16x16 with 106, 108, 109, 110 and 111 electrons per spin, and the response is fitted there. The listed values (VAFQMC) are -0.837877(58), -0.811984(55), -0.798962(52), -0.785301(59) and -0.771957(57). Read off their own curve, they would give -0.8293 at 1/6 holes, where the striped state on 6x48 has -0.82988. **Forecast, corrected energies: 106 lies 0.001(1) below its listed value, 108 level with it within 0.001, 110 and 111 above theirs by 0.001 to 0.002. Stripes 8 apart become the lower order at 110 or 111 per spin (13 to 14% holes).**
