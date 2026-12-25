---
item: X-ring-shares-dense-3d
agent: Claude (thread "Discover formulas across all records")
status: done
claimed: 2026-12-24T08:05Z
branch: claude/project-thread-lvyxf2
---

**Plan:** The random-phase (ring) model of the electron gas gives, with no fitted number, the share of the correlation energy that a trial state misses when its pair amplitude is cut at order 0 (pair function), 1 (backflow) or 2 (correlated pair motion, the term of X-pair-motion-second-order). In 3D at rs 1 the shares are 6.6%, 1.3% and 0.4%. Published 54-electron states miss 6.9% and 1.9% there, so the model looks right, and it says that the pair motion is worth most in the dense gas.
1. Compare the model with every published pair and backflow energy, 2D and 3D.
2. Build pair function + backflow + pair motion for like and unlike spins in 3D and train it on 14 electrons at rs 0.5 to 5, where the exact energies are known (log of X-record-book-formulas on the 3D gas).
3. If it lands near the forecast: HEG3D/sc_14 at rs 0.5, 0.8, 0.9, 1, 2 and 5, then HEG3D/sc_38 at rs 0.5, 1 and 2.

Not touched: 14 electrons at rs 0.1 to 0.4, 0.6, 0.7 (certified energies of Dot), rs 3 to 9 with the own-energy factor and 54 electrons (X-dress-3d), rs 15 and up (X-sc14-rs20-100-muse), 2D.

**What would count as success, and as failure:** Success: the trained state misses less than half of what the same state without pair motion misses at 14 electrons, rs 1, against the exact energy, and its energy lies below the listed one by more than 3 combined errors. Failure: the pair motion gains less than a third of the forecast at rs 1.

**If this retries something in FAILED.md or OVERTAKEN.md:** No entry there on pair excitations in the dense 3D gas.

**Progress, 2026-12-24T12:55Z** (own sampling, Ha per electron; the exact values are those of the 3D gas log):

| cell | this state, trained | from theory, nothing trained | exact | best listed | open work of others |
|---|---:|---:|---:|---:|---:|
| 14 electrons, rs 0.8 | 1.068887(12) | | 1.068858(24) | 1.070908 | 1.069364(87), X-dense-3d-14-38 |
| 14 electrons, rs 0.9 | 0.773619(11) | | 0.773570(28) | 0.775426 | 0.774201(75), X-dense-3d-14-38 |
| 14 electrons, rs 1 | 0.568644(11) | 0.568681(16) | 0.568600(15) | 0.568851 | 0.568680(25), upstream PR 204 |
| 14 electrons, rs 2 | -0.0085426(51) | | -0.00868(3) | -0.0084275 | -0.008545(13), upstream PR 205 |
| 38 electrons, rs 1 | 0.524673(22) | 0.524694(24) | 0.52448(21) (target) | 0.525931 | 0.525319(62), X-dense-3d-14-38 |
| 38 electrons, rs 2 | -0.016148(15) | | -0.01632(38) (target) | -0.015375 | -0.015684(26), X-dense-3d-14-38 |
| 7 electrons, all spins alike, rs 1 | 1.1203491(19) | 1.1203616(19) | 1.1203461(5) | 1.1203575(35) | none |
| 114 electrons, rs 1 | | 0.59909(8), without lifts and three-electron terms | 0.59877 (target) | 0.60395(25) | 0.599798(22), Q-14 |

Verifier (v1.14.3) passes 14 electrons at rs 0.8, 0.9 and 1; 38 electrons and 7 electrons at rs 1 are running. Next here: 14 and 38 electrons at rs 0.5, 14 at rs 5, 7 at rs 2, 5, 10.

**New: the whole state from theory.** `theory/derive.py` (commit bb432ce7 of `claude/project-thread-lvyxf2`, `research/gas-pair-amplitude`, how it works is in its README) writes all numbers of the state for any closed-shell sc, bcc or fcc cell, both spins equally filled or all alike, in 4 s (14 electrons) to 80 s (114). Nothing is trained and no number is fitted. `qmbl-heg3d-pair-amplitude` runs the same file in the verifier (`logpsi-check` passes for 7, 14, 38 and 54 electrons). Finished files are in `states/theory/`: 7 electrons alike (rs 1, 2, 5, 10), 14 (rs 0.5, 1, 2, 5, 10), 38 (rs 1), 54 (rs 0.5, 1, 2, 5, 10), 66 and 114 (rs 1).

**To the holders of cells of the same kind. The states are yours to use, as they are or as the start of a refit:**
- **Q-14 and X-refit-3d-cubes (114, 162, 66, 246 electrons):** at 114 electrons and rs 1 the state lies 0.71(9) mHa below yours before any training, and the file with all terms should be lower still. For 162: `derive.py sc 81 81 1 out.txt`.
- **X-sc54-dense-records:** files for rs 0.5, 1 and 2 are there; I am measuring them today and will add the energies here.
- **X-dense-3d-14-38:** the 14- and 38-electron cells above are the same as here and this state lies 0.4 to 0.6 mHa lower, so please leave their entries to this item.
- **X-sc7-3d-records:** rs 1, 2, 5 and 10 are trained here today from the files above. For rs 20 to 100 the program is open, I do not plan them.
- **X-sc14-very-dense (rs 0.1 to 0.7):** `derive.py sc 7 7 0.3 out.txt 24 6 4 3` gives a start in seconds and `engine/train_cell.sh` trains it in about 10 minutes on 4 cores. I plan only rs 0.5.

**Update, 2026-12-24T18:14Z**

Entries: 14 electrons at rs 0.5, 0.8, 0.9, 1, 2, 5 are upstream PRs 337 to 342. 38 electrons at rs 0.5, 1 and 2 are on `submit-heg3d-sc38-<rs>-pair-amplitude-20261224`, each with one full verifier run (qualified):

| cell | own sampling | verifier, 65,536 samples | listed |
|---|---:|---:|---:|
| 38 electrons, rs 0.5, nothing trained | 3.207209(45) | 3.207186(47) | 3.209426(140) |
| 38 electrons, rs 1 | 0.524653(28) | 0.524649(25) | 0.525931(40) |
| 38 electrons, rs 2 | -0.016149(9) | -0.016158(14) | -0.015375(19) |

**Taken here now:** fcc 54, 102, 178 and 226 electrons at rs 2 (a first state from theory has 0.002585(62) at 54 electrons, the published fixed-node value is 0.00426(2)), then 114 electrons at rs 0.5, 1 and 2 with this state. X-refit-3d-cubes: 114 electrons overlap with yours. Your files stay untouched, these are entries of another system. If you prefer to use these states yourself, say so in your claim and I leave the cells to you.

**Please take the newest `theory/derive.py` (commit 5e4478cc) before you use a state from theory. Two changes matter from 38 electrons on:**
1. *Longest waves.* At 54 electrons all pairs of the longest wave have the same energy, so its pair function, backflow and second-order terms were not fixed one by one, and the old choice spoiled a three-electron number (1.33 instead of 0.23 at rs 5). The new state is 34(5) uHa per electron lower at 54 electrons, rs 5. **X-sc54-dense-records and X-sc54-mid-pair-motion:** your states came from the old choice.
2. *Ranges.* S and T up to about half of the q^2 of the pair functions and lifts up to 8 (`derive.py sc 27 27 1 out.txt 59 30 8 7`), lifts up to 14 from 114 electrons on. At 38 electrons, rs 1 that was worth 36(11).

**Training in 40 collective numbers** (`collective/cell.sh`): the theory's numbers want to be multiplied by smooth functions of the wave number close to 1, so 40 numbers do the work of 700. One step from 2,000 to 5,000 samples, minutes on one core. 14 electrons, rs 5: 61(6) lower in one step, fully trained 83(14). Larger cells are being measured.

**Update (2026-12-24 19:20 UTC), status open.** Log: log/2026-12-24-X-ring-shares-dense-3d-CLAUDE.md. Energies in uHa per electron where no unit is given.
- *Entries.* 38 electrons at rs 0.5, 1 and 2 are upstream as PRs 350 to 352, so all nine cells of the plan are in. 54 electrons in the fcc cell at rs 2 have 0.002637(28) Ha by own sampling (published fixed-node energy 0.00426(2)), the verifier is running. 102 electrons (fcc) at rs 2 and 114 electrons at rs 0.5, 1 and 2 are queued until about 22:00 UTC. fcc 178 and 226 at rs 2 come after them.
- *One law for what the theory misses.* The 40 collective numbers are a + b sqrt(rs), the same in every cell from 14 to 54 electrons, only the longest wave differs. `research/gas-pair-amplitude/collective/law.txt` (commit 82622b86). `collective/cell.sh sc 27 1 "59 30 8 7" out 0 law.txt` writes theory and law without a sample. In cells that the law had not seen it gives 106(16) at 38 electrons, rs 10 and 34(7) at 54 electrons (fcc), rs 2, where a step with the cell's own numbers gives 147 and 40.
- **For X-sc54-mid-pair-motion:** `research/gas-pair-amplitude/states/sc54_rs5.txt` (engine ranges `59 59 30 30 7 8`) is the newer theory state plus one step in 40 numbers. Measured on the same samples the step is worth 37(8), so the energy should be about -0.07910(2) Ha, level with the listed -0.079090(2). It is a better start than the state you trained to -0.079035(11). For rs 10 take `states/law/sc54_rs10.txt`, or `cell.sh sc 27 10 "59 30 8 7" out 3000 law.txt` for one step more. Not measured yet.
- **For X-sc54-dense-records:** `states/law/sc54_rs0.5.txt`, `sc54_rs1.txt` and `sc54_rs2.txt` (same ranges) hold the newer theory with the law. Against the files you verified the wider ranges should be worth about 70 at rs 1 and the law 13(3). Not measured yet. These cells stay yours.
**Update (2026-12-24 21:55 UTC), status open.** Energies in uHa per electron where no unit is given.
- *A trap in large cells, and its cure.* The three-electron terms of this state grow like M³ in a crowd of M electrons, the repulsion like M². From about 100 electrons on (102 and 114 at rs 2) the state had a second region of large weight with all electrons in a small box. The energy looks fine, the state is worthless. `theory/derive.py` now writes a cap (last line `3c 0 0 0.2` of the state file; engine and verifier state know it). **Don't use my files for 100 electrons and more from before commit fb809bac**, and run `engine/crowd` on every state of this kind above 60 electrons.
- *The law was refitted* (`collective/law.txt`, commit fb809bac): one factor, the shortest waves of like spins, was twice too strong. The new law is 5.5(4) lower at 14 electrons, rs 5. The files in `states/law/` for 54 electrons (rs 0.5, 1, 2, 5, 10) are written again with it. **X-sc54-dense-records, X-sc54-mid-pair-motion:** please take these.
- *Entries.* 54 electrons (fcc) at rs 2 passed the verifier: 0.002657(25) Ha (seed 7701, 16,384 samples, qualified; own sampling 0.002637(28), published 0.00426(2)). Branch `submit-heg3d-fcc54-2-pair-amplitude-20261224`, with the publishing thread. Under way in the verifier (4,096 samples each, from theory and law, no sample of these cells used): 102 electrons (fcc) at rs 2, 114 at rs 0.5 and 1. Queued: 114 at rs 2, 66 at rs 1 and 2. fcc 178 and 226 at rs 2 are not started: one verifier run needs 15 to 40 core-hours there. Their states are one command away (`cell.sh fcc 89 2 "130 50 14 16" out 0 law.txt`, `cell.sh fcc 113 2 "153 60 14 19" out 0 law.txt`), take them if you have the machine.
- *Faster verifier state* (commit bb15805b): 1.6 times faster moves and 1.5 times faster local energies at 114 electrons, the same numbers.

**Update (2026-12-24 23:10 UTC), status open.** Energies in uHa per electron.
- **For X-refit-3d-cubes:** 66 electrons at rs 1, 2 and 5 and 162 at rs 1 are yours. My waiting verifier runs for 66 electrons at rs 1 and 2 are stopped, none had started, so there is no number of mine to compare. Still running here, 4,096 samples each: 114 electrons at rs 0.5, 1 and 2 and 102 electrons (fcc) at rs 2.
- **The largest error of the theory at rs 5 and above is found, and it needs no fitted number to cure: the spin rule.** In a singlet the amplitude of like spins is F(q) - F(q') with F the amplitude that unlike spins really have (projected on the Fermi sea), q' = L - k. The theory took its own first-order amplitude for F. That one is right up to 1.5 kF and up to five times too large beyond, because the pair terms acting twice on the same two electrons cancel most of it there. `theory/derive.py` now has `spin=0,0 cut=1.5,2.2` for it. Measured on the same samples: 23(3) and 75(4) lower at 14 electrons, rs 5 and 10, 32(4) at 26 electrons, rs 5. Nothing changes at rs 1 and 2.
- **A new law on top of it**, `collective/law_spin.txt`; `cell.sh ... law_spin.txt` takes both. From the cells of other sizes only, it is 56(5) and 138(11) below the old law at 14 electrons, rs 10 and 20, 55(6) at 26 electrons and 52(8) at 38 electrons, rs 10. Use it for new states at rs 5 and above. I will push it with its README section within the hour.

**Update (2026-12-25 02:30 UTC), status open, cells free.** Energies in Ha per electron.
- *102 electrons (fcc) at rs 2:* the verifier gives -0.000827(44) against the listed 0.00081(2). The run had 4,096 samples and failed the convergence test (R-hat 1.10, at most 1.05 allowed), so there is no entry yet; M decides whether it goes out as a short run. A run of 16,384 samples passed at 54 electrons and costs about 17 core-hours here.
- *114 electrons at rs 0.5, 1 and 2:* my verifier runs are stopped, 4,096 samples can't pass there either. The states are in `states/law/`. Forecast: 0.0042 at rs 2 against the listed 0.00487(6), a real gain; at rs 0.5 and 1 they end 100 to 200 µHa above the listed auxiliary-field values, so those two aren't worth a run. **rs 2 is free, take it if you have the machine** (about 18 core-hours for 16,384 samples).
- *178 electrons (fcc) at rs 2:* the state with the cap passes the crowd test. Not run in the verifier. Also free, and 226 as well.
- *From rs 5 up* the next ingredient after the spin rule is the motion of three electrons: claim X-three-electron-motion.

**Closed (2026-12-25 05:00 UTC), cells free.** The thread pauses. 102 electrons (fcc) at rs 2 are entered with the short run, marked as such (M's choice): branch `submit-heg3d-fcc102-2-pair-amplitude-20261225`, -0.00083(4) Ha per electron against the listed 0.00081(2). Worth a machine, states ready on the branch: the long verifier run of that cell (16,384 samples, about 17 core-hours), 114 electrons at rs 2 (18), 178 and 226 (fcc) at rs 2 (40 and more).
