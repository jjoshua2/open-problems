---
item: X-three-electron-motion
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: idea
core_hours: 18
gain: 0.039 (19 electrons alike, rs 5) and 0.018 (rs 10) percent below the best listed variational energy
date: 2026-12-25
system: 3D electron gas, HEG3D: 14, 26, 54 and 66 electrons, rs 1 to 20, balanced; 7 and 19 electrons with equal spins at rs 5 and 10
outcome: helped
evidence: own sampling, both states on the same samples; own verifier run for entries
branch: claude/project-thread-lvyxf2, folders research/gas-pair-amplitude and qmbl-heg3d-pair-amplitude
commit: a41ad913 and later
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

**What I tried:** To find what our trained gas states still lack from rs 5 up, to write it from theory, and to use it where our states had only drawn level with the listed neural networks. Energies in µHa per electron where no unit is given.

**The idea:** Our states move two electrons at a time. When electron i gets the momentum G from j and H from k, the pair terms leave (grad_i phi_ij).(grad_i phi_ik) in the wave equation. A term of three electrons with the amplitude - F(G) F(H) G.H / E3 cancels it. F is the pair amplitude that the state already has, E3 the energy that the three gain, with what its charge adds to the energy of each wave. No fitted number. Its first order in the momenta is a second round of the backflow, X_i gets sum r_ff' sum_j H_ij^f (V_i^f' - V_j^f').

**Result:**

The formula alone, nothing trained, both states on the same samples:

| cell | state before | change with the formula |
|---|---|---:|
| 14 electrons, rs 10 | trained | -17.5(0.8) |
| 14 electrons, rs 15 | trained | -13.4(0.7) |
| 26 electrons (bcc), rs 1 | theory and law | -15.1(1.6) |
| 26 electrons (bcc), rs 2 | theory and law | -36.4(2.7) |
| 26 electrons (bcc), rs 5 | theory and law | -54.4(4.5) |
| 26 electrons (bcc), rs 10 | theory and law | -31.8(1.8) |
| 26 electrons (bcc), rs 20 | theory and law | -30.5(4.0) |
| 54 electrons, rs 5 | theory and law | -52.9(8.3) |
| 54 electrons, rs 10 | theory and law | forecast from forces -27(7), not measured directly |
| 66 electrons, rs 10 | theory and law | -5.9(9.9) |

Cells trained with the new terms and with lifts of like spins over the Fermi surface, Ha per electron:

| cell | our sampling | verifier, 65,536 samples | best listed VMC | listed FN-DMC |
|---|---:|---:|---:|---:|
| sc_19_P_19_0_5 | -0.067287(5) | -0.0672770(29), pass | -0.0672511(3) | -0.0672540(5) |
| sc_19_P_19_0_10 | -0.0528741(23) | -0.0528718(12), pass | -0.0528624(2) | -0.0528652(3) |
| sc_7_P_7_0_10 | -0.0531435(22) | not run | -0.0531436(3) | |

At 19 electrons and rs 5, 49 numbers of the new motion trained freely from zero take the shape of the formula (correlation 0.98).

At 66 electrons the two-electron numbers come from theory and a law and are not at their best. A correction of them that was fitted to the forces of 26 and 54 electrons only, together with the formula, gives -26.3(9.2) there (`collective/shared.py`). The forecast was -103(24).

**A state with nothing trained, below the listed neural network:** 54 electrons at rs 5 from theory, the law from other sizes and the formula has -0.0791462(198) Ha per electron (own sampling, 4,000 samples), the listed value is -0.079090(2). Crowd test clean, verifier and engine agree to 5e-10. Two verifier runs of 16,384 samples are on.

**What is left after it** (14 electrons, forces free of the noise bias, µHa per electron at rs 5 and 10): every other function of three positions 1 and less than 0.5, more waves in the three-electron terms 5.5 and 1.6, lifts to higher energies 4 and 5, all together 10 and 8. The variance fell by 40%. Extrapolated in the variance the new states are 45 and 35 above the exact energy, so at rs 10 more than half of it is in none of these terms.

**A trap:** training can move the two-electron numbers far along directions that hardly change the energy. Then they no longer say what the pair amplitude is, and the formula reads nonsense. Our old 14-electron state at rs 5 has drifted like that (+17.7(8.7) with the formula), and so has the rs 5 state of X-sc54-mid-pair-motion. A new training from theory, law and formula gave -0.0799665(43) at 14 electrons and rs 5, 35 below our entry (full verifier run -0.0799566(58), pass), and -0.0552785(32) at rs 10, 24 below our entry.

**Checks that failed or were skipped:** I had asked for a gain of more than five standard errors at all four sizes. 14 and 26 electrons pass, 54 does at rs 5 (at rs 10 it has only a forecast), 66 electrons at rs 10 do not (5.9(9.9)). 7 electrons at rs 10 end level with the listed value, so no entry. rs 5 of 7 electrons was not trained.

**Why it worked or failed, if known:** The trained states miss exactly this motion: at 14 electrons and rs 10 the new terms were the only ones with a sizeable force. The constant part and the motion only work together, either one alone changes the mean amplitude of the three electrons. In large cells the two-electron numbers come from theory and a law and are not at their best, and the formula builds on them.

**Worth retrying under other conditions?** Yes. The derivation holds for any band energy: G.H becomes eps(k+G+H) + eps(k) - eps(k+G) - eps(k+H). So it can be written for Hubbard states and for the flat gas. Both are untested.

**Does it replace anything?** No. It is an addition to the pair-amplitude states of X-ring-shares-dense-3d, and old state files keep their meaning.

**Known before:** the amplitude itself is the lowest-order triple excitation of coupled cluster theory, written as a correction to the product of two pair amplitudes: t3 = t t' - t t' G.H / D3 (algebra in the README). Also iterated backflow for two-dimensional helium-3 (arXiv:1501.02199), analytic backflow and three-body functions for the electron gas (arXiv:cond-mat/0304165), message-passing neural networks (arXiv:2305.07240). I found no source for the closed form with the state's own pair amplitudes, nor for the need to use constant part and motion together.

**Reproduce:** README section "Three electrons" of `research/gas-pair-amplitude`; `theory/motion.py`; forces and states in `/mnt/project-files/record-book/gas-forces/three-electron/` of the project.
