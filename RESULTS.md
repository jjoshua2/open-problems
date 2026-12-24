# Best result per system

Brought up to date on 2026-12-24 (new entries read up to #234) from the logs and from the files of every open pull request.

Four kinds of number are kept apart here. Don't mix them in a comparison.

1. **Official**: measured by the leaderboard's own verifier on its own hardware.
2. **Our verifier runs**: we ran the official scoring code ourselves.
3. **Our own sampling**: an estimate from our scripts, sometimes reweighted from another state's samples.
4. **Research only**: numbers in the research notes that were never submitted.

## Read this first

- **The first refit of [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) (114 electrons, rs 50) had no valid energy**, -19771.2, because it hid weight in a tight cluster ([log](log/2026-12-23-X-refit-crowding-CLAUDE.md)). The corrected state went live on 2026-12-24 at -19772.4 ± 0.2 ([log](log/2026-12-24-X-refit-114b50-CLAUDE.md)).
- **Our 3D cubes with 114, 162 and 246 electrons had the same defect**, so the nine energies in the first [Q-14 log](log/2026-12-23-Q-14-CLAUDE.md) are withdrawn. The cap is in, and the refits are running.
- **Any state with a three-electron term that is quadratic in a neighbour sum needs a crowded-start test.** The verifier's gates don't catch this ([Q-15](log/2026-12-23-Q-15-crowding-CLAUDE.md)).
- **[#223](https://github.com/quantum-many-body-leaderboard/open-problems/pull/223) (3D, 14 electrons, rs 50) is not below the listed value**, although its text says that none is listed. The leaderboard has -14626.31 ± 0.06 from [Pescia and others (2024)](https://arxiv.org/abs/2305.07240).
- **Another team (scidis) opened entries on 13 cells where we have one.** It is ahead of our bare determinants in [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86), and of [#134](https://github.com/quantum-many-body-leaderboard/open-problems/pull/134) and [#145](https://github.com/quantum-many-body-leaderboard/open-problems/pull/145). See the last column.

## Official results from this account

**None of our pull requests has been officially measured yet.** 126 entries are open.

What the official data does contain from this account is exact rows, submitted through the main QMBL repository and accepted: 17 Holstein chains, 5 small spin systems, 2 small Hubbard clusters, the 6x6 J1-J2 cell at J2 = 0.35, and further small chains (including the 8-site Ising chains).

## Evidence behind the 126 open entries

| Evidence | Open PRs |
|---|---:|
| two full verifier runs by us, both passed | 21 |
| deterministic (tensor network or exact), no sampling error | 20 |
| one longer verifier run by us, qualified with warnings | 1 |
| six full-budget seeds by us; the first pair disagrees, so it does not pass yet | 1 |
| our own sampling pooled with a reduced-budget verifier run that qualified | 7 |
| one short verifier run by us, convergence check failed | 23 |
| our own sampling, no verifier run | 52 |
| **withdrawn: fails the crowded-start test** | 1 |

([#88](https://github.com/quantum-many-body-leaderboard/open-problems/pull/88) is a schema change, not an entry.)

## Every system with an entry

HEG energies are in µHa per electron, with rs the last number in the name. Other energies are per site, and Impurity energies are totals. "To beat" is the best variational value in the official data on 2026-12-23. "Live entry" is what the pull request states now. A bold number under "Evidence" is what our full runs give for the same state: quote that one. "Margin" is in combined standard errors, from the full runs where there are any, and the leaderboard asks for more than 2. A large margin from weak evidence is still weak evidence. Rival numbers are the other teams' own, not checked by us. Whether a pull request is open was read from the repository's git references, not from its page.

### HEG2D

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| square_18_P_9_9_0.1 | no value listed | 40269110.3 ± 12433.1 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full verifier runs by us, both passed | rival [#211](https://github.com/quantum-many-body-leaderboard/open-problems/pull/211) (scidis) states 40131098.5 ± 678.2, **lower than ours** |
| square_18_P_9_9_0.5 | no value listed | 607083.9 ± 2486.6 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full verifier runs by us, both passed | rival [#212](https://github.com/quantum-many-body-leaderboard/open-problems/pull/212) (scidis) states 493256.1 ± 117.2, **lower than ours** |
| square_18_P_9_9_1 | no value listed | -161879.2 ± 1243.3 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full verifier runs by us, both passed | rival [#213](https://github.com/quantum-many-body-leaderboard/open-problems/pull/213) (scidis) states -258381.9 ± 52.5, **lower than ours** |
| square_18_P_9_9_2 | no value listed | -197294.9 ± 621.7 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full verifier runs by us, both passed | rival [#214](https://github.com/quantum-many-body-leaderboard/open-problems/pull/214) (scidis) states -271926.8 ± 22.2, **lower than ours** |
| square_21_P_21_0_20 | -46456.4 ± 0.3 | -46492.2 ± 3.9 | [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) | 44.2 | two full verifier runs by us, both passed: **-46491.1 ± 0.7** |  |
| square_21_P_21_0_30 | -32017.1 ± 0.3 | -32049.7 ± 3.3 | [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) | 52.4 | two full verifier runs by us, both passed: **-32047.4 ± 0.5** | rival [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) states -32019.8 ± 0.9, higher |
| square_21_P_21_0_40 | -24462.7 ± 0.2 | -24497.2 ± 2.3 | [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) | 77.7 | two full verifier runs by us, both passed: **-24497.0 ± 0.4** | [#26](https://github.com/quantum-many-body-leaderboard/open-problems/pull/26) closed |
| square_21_P_21_0_75 | -13457.0 ± 1.0 | -13496.0 ± 1.1 | [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16) | 39.1 | two full verifier runs by us, both passed: **-13496.8 ± 0.2** | rival [#207](https://github.com/quantum-many-body-leaderboard/open-problems/pull/207) (scidis) states -13491.2 ± 0.3, higher |
| square_26_P_13_13_0.1 | no value listed | 45983769.3 ± 11851.7 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full verifier runs by us, both passed | rival [#215](https://github.com/quantum-many-body-leaderboard/open-problems/pull/215) (scidis) states 45812146.4 ± 821.5, **lower than ours** |
| square_26_P_13_13_0.5 | no value listed | 868744.9 ± 2370.3 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full verifier runs by us, both passed | rival [#216](https://github.com/quantum-many-body-leaderboard/open-problems/pull/216) (scidis) states 732862.9 ± 159.8, **lower than ours** |
| square_26_P_13_13_5 | -149486.3 ± 2.9 | -149662.4 ± 50.2 | [#130](https://github.com/quantum-many-body-leaderboard/open-problems/pull/130) | 12.0 | two full verifier runs by us, both passed: **-149601.8 ± 9.2** |  |
| square_26_P_13_13_10 | -85336.2 ± 1.4 | -85510.7 ± 18.4 | [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45) | 37.9 | two full verifier runs by us, both passed: **-85481.6 ± 3.5** |  |
| square_26_P_13_13_20 | -46234.3 ± 0.7 | -46346.0 ± 9.0 | [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) | 12.3 | our own sampling, no verifier run | flow backflow plus extra pairing: 2.6 ± 2.7 lower, unresolved ([C-03](log/2026-12-23-C-03-MUSE.md)) |
| square_26_P_13_13_30 | -31849.9 ± 0.4 | -31962.1 ± 1.4 | [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) | 77.5 | one longer verifier run by us, qualified with warnings | of 16 squeezed starts, the two tightest stay trapped ([C-03](log/2026-12-23-C-03-MUSE.md)). Fixed-node runs show that a state near -31996 exists on zeros we already have ([log](log/2026-12-23-X-fixed-node-26-rs30-CLAUDE.md)) |
| square_26_P_13_13_50 | -19659.0 ± 4.0 | -19825.1 ± 1.4 | [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) | 39.1 | one short verifier run by us, convergence check failed | our capped 16-step line is 9.9 ± 3.2 higher ([C-04](log/2026-12-23-C-04-MUSE.md)). Full runs and crowded starts are claimed (Q-04, O-08); rival [#209](https://github.com/quantum-many-body-leaderboard/open-problems/pull/209) (scidis) states -19791.3 ± 0.6, higher |
| square_37_P_37_0_5 | -143730.0 ± 40.0 | -144666.1 ± 15.8 | [#131](https://github.com/quantum-many-body-leaderboard/open-problems/pull/131) | 22.9 | two full verifier runs by us, both passed: **-144649.0 ± 2.9** | the refitted size-transfer family ties with it ([log](log/2026-12-23-X-refit-37p5-CLAUDE.md)) |
| square_37_P_37_0_10 | -84641.2 ± 1.7 | -84896.3 ± 1.1 | [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) | 114.6 | two full verifier runs by us, both passed: **-84897.1 ± 1.4** | refitted on 2026-12-23 ([log](log/2026-12-23-X-refit-37p10-CLAUDE.md)); passes the crowded-start test |
| square_37_P_37_0_20 | -46282.7 ± 0.4 | -46324.0 ± 3.7 | [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47) | 70.0 | six full-budget seeds by us; the first pair disagrees, so it does not pass yet: **-46322.5 ± 0.4** |  |
| square_37_P_37_0_30 | -31909.5 ± 0.3 | -31957.4 ± 3.3 | [#40](https://github.com/quantum-many-body-leaderboard/open-problems/pull/40) | 75.9 | two full verifier runs by us, both passed: **-31955.5 ± 0.5** |  |
| square_37_P_37_0_40 | -24378.5 ± 4.0 | -24452.8 ± 1.8 | [#17](https://github.com/quantum-many-body-leaderboard/open-problems/pull/17) | 16.9 | one short verifier run by us, convergence check failed | too slow for full runs on 4 CPU cores with the plain verifier ([log](log/2026-12-23-Q-04-37p40-Claude.md)); rival [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) states -24397.0 ± 0.7, higher |
| square_37_P_37_0_75 | -13438.0 ± 0.5 | -13481.6 ± 0.9 | [#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22) | 80.0 | two full verifier runs by us, both passed: **-13480.2 ± 0.2** |  |
| square_42_P_21_21_0.1 | no value listed | 42301661.7 ± 8613.2 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full verifier runs by us, both passed | rival [#217](https://github.com/quantum-many-body-leaderboard/open-problems/pull/217) (scidis) states 42194402.0 ± 2179.2, **lower than ours** |
| square_42_P_21_21_0.5 | no value listed | 709645.7 ± 1722.6 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full verifier runs by us, both passed | rival [#218](https://github.com/quantum-many-body-leaderboard/open-problems/pull/218) (scidis) states 599660.7 ± 288.3, **lower than ours** |
| square_42_P_21_21_5 | -149635.0 ± 3.9 | -150803.4 ± 2.8 | [#142](https://github.com/quantum-many-body-leaderboard/open-problems/pull/142) | 244.8 | our own full run with the verifier's samplers and gates, own Laplacian | three-stage backflow with pair excitations, live since 2026-12-24 ([log](log/2026-12-24-X-extended-backflow-42b5-CLAUDE.md)); passes the crowded-start test |
| square_42_P_21_21_10 | -85442.5 ± 0.8 | -85763.6 ± 1.1 | [#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93) | 236.1 | our own full run with the verifier's samplers and gates, own Laplacian | three-stage backflow with pair excitations, live since 2026-12-24 ([log](log/2026-12-24-X-extended-backflow-42b10-CLAUDE.md)); passes the crowded-start test |
| square_42_P_21_21_20 | -46235.3 ± 0.5 | -46315.0 ± 8.5 | [#48](https://github.com/quantum-many-body-leaderboard/open-problems/pull/48) | 9.4 | our own sampling, no verifier run |  |
| square_42_P_21_21_30 | -31840.9 ± 0.4 | -31923.5 ± 5.0 | [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) | 16.5 | our own sampling, no verifier run |  |
| square_42_P_21_21_50 | -19654.0 ± 3.0 | -19785.3 ± 1.9 | [#20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/20) | 43.9 | two full verifier runs by us, both passed: **-19786.6 ± 0.4** | [#18](https://github.com/quantum-many-body-leaderboard/open-problems/pull/18) closed |
| square_57_P_57_0_5 | -142250.0 ± 50.0 | -143668.5 ± 4.5 | [#110](https://github.com/quantum-many-body-leaderboard/open-problems/pull/110) | 28.3 | our own sampling, no verifier run | refitted on 2026-12-23 ([log](log/2026-12-23-X-refit-57p5-CLAUDE.md)); passes the crowded-start test; [#132](https://github.com/quantum-many-body-leaderboard/open-problems/pull/132) closed |
| square_57_P_57_0_10 | -83900.0 ± 50.0 | -84598.5 ± 2.1 | [#54](https://github.com/quantum-many-body-leaderboard/open-problems/pull/54) | 14.0 | our own sampling, no verifier run | refitted on 2026-12-23 ([log](log/2026-12-23-X-refit-57p10-CLAUDE.md)); passes the crowded-start test; rival [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) states -84561.8 ± 1.6 |
| square_57_P_57_0_20 | -46070.0 ± 25.0 | -46213.8 ± 4.1 | [#66](https://github.com/quantum-many-body-leaderboard/open-problems/pull/66) | 5.7 | one short verifier run by us, convergence check failed | rival [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) states -46198.9 ± 0.9, higher |
| square_57_P_57_0_30 | -31825.0 ± 5.0 | -31885.8 ± 3.7 | [#133](https://github.com/quantum-many-body-leaderboard/open-problems/pull/133) | 9.8 | one short verifier run by us, convergence check failed | rival [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) states -31888.2 ± 0.7, level with ours |
| square_57_P_57_0_40 | -24360.0 ± 5.0 | -24426.2 ± 0.2 | [#115](https://github.com/quantum-many-body-leaderboard/open-problems/pull/115) | 13.2 | our own sampling, no verifier run | refitted with a limit per electron, live since 2026-12-24 ([log](log/2026-12-23-X-refit-57p40-CLAUDE.md)); passes the crowded-start test; rival [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) states -24381.0 ± 0.6, higher |
| square_57_P_57_0_75 | -13427.5 ± 0.5 | -13471.6 ± 0.7 | [#177](https://github.com/quantum-many-body-leaderboard/open-problems/pull/177) | 53.6 | our own sampling, no verifier run | capped ([Q-16](log/2026-12-23-Q-16-MUSE.md)) |
| square_58_P_29_29_1 | -201450.0 ± 250.0 | -204364.7 ± 217.4 | [#134](https://github.com/quantum-many-body-leaderboard/open-problems/pull/134) | 8.8 | one short verifier run by us, convergence check failed | rival [#210](https://github.com/quantum-many-body-leaderboard/open-problems/pull/210) (scidis) states -205366.6 ± 27.8, **lower than ours** |
| square_58_P_29_29_5 | -148800.0 ± 50.0 | -149059.4 ± 41.3 | [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135) | 4.0 | one short verifier run by us, convergence check failed | **A lower published value exists:** -149511.1 ± 0.5 ([Drummond and Needs 2009](library/papers/drummond-2009-fermi-fluid.md)). The leaderboard does not list it. N-09 is working on it. Not a pure spin state: S² is 3.6 ± 0.7, should be 0 ([log](log/2026-12-23-X-gas-spin-law-CLAUDE.md)) |
| square_58_P_29_29_10 | -85000.0 ± 10.0 | -85253.8 ± 15.4 | [#76](https://github.com/quantum-many-body-leaderboard/open-problems/pull/76) | 13.8 | one short verifier run by us, convergence check failed |  |
| square_58_P_29_29_20 | -46125.0 ± 10.0 | -46226.9 ± 6.3 | [#75](https://github.com/quantum-many-body-leaderboard/open-problems/pull/75) | 8.6 | one short verifier run by us, convergence check failed |  |
| square_58_P_29_29_30 | -31654.5 ± 3.0 | -31842.2 ± 5.2 | [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74) | 31.5 | one short verifier run by us, convergence check failed | **our state with the half-strength three-electron patch is at -31877.6 ± 4.1** in one short verifier run, not entered ([C-01](log/2026-12-23-C-01-Hubbard.md)) |
| square_58_P_29_29_50 | -19650.5 ± 2.5 | -19773.3 ± 1.9 | [#19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19) | 38.8 | one short verifier run by us, convergence check failed | not a pure spin state: S² is 4.7 ± 0.8, should be 0 ([log](log/2026-12-23-X-gas-spin-law-CLAUDE.md)) |
| square_69_P_69_0_5 | -143100.0 ± 50.0 | -144298.2 ± 16.4 | [#136](https://github.com/quantum-many-body-leaderboard/open-problems/pull/136) | 22.8 | one short verifier run by us, convergence check failed | [#111](https://github.com/quantum-many-body-leaderboard/open-problems/pull/111) closed |
| square_69_P_69_0_10 | -84120.0 ± 30.0 | -84511.3 ± 18.6 | [#77](https://github.com/quantum-many-body-leaderboard/open-problems/pull/77) | 11.1 | one short verifier run by us, convergence check failed |  |
| square_69_P_69_0_20 | -46085.0 ± 5.0 | -46247.6 ± 4.2 | [#137](https://github.com/quantum-many-body-leaderboard/open-problems/pull/137) | 24.9 | one short verifier run by us, convergence check failed | [#113](https://github.com/quantum-many-body-leaderboard/open-problems/pull/113) closed; rival [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) states -46240.0 ± 0.8, level with ours |
| square_69_P_69_0_30 | -31852.5 ± 4.0 | -31903.6 ± 14.1 | [#116](https://github.com/quantum-many-body-leaderboard/open-problems/pull/116) | 3.5 | our own sampling, no verifier run | rival [#155](https://github.com/quantum-many-body-leaderboard/open-problems/pull/155) (yiannosste) states -31901.2 ± 0.6, level with ours |
| square_69_P_69_0_40 | -24375.5 ± 2.0 | -24432.5 ± 0.2 | [#151](https://github.com/quantum-many-body-leaderboard/open-problems/pull/151) | 28.4 | our own sampling, no verifier run | refitted with a limit per electron, live since 2026-12-24 ([log](log/2026-12-23-X-refit-69p40-CLAUDE.md)); passes the crowded-start test |
| square_69_P_69_0_75 | -13430.5 ± 0.5 | -13459.1 ± 0.8 | [#181](https://github.com/quantum-many-body-leaderboard/open-problems/pull/181) | 30.4 | our own sampling, no verifier run | capped ([Q-16](log/2026-12-23-Q-16-69-113-MUSE.md)) |
| square_74_P_37_37_1 | -207800.0 ± 400.0 | -216403.0 ± 201.2 | [#139](https://github.com/quantum-many-body-leaderboard/open-problems/pull/139) | 19.2 | one short verifier run by us, convergence check failed |  |
| square_74_P_37_37_5 | -147350.0 ± 50.0 | -150111.6 ± 2.5 | [#92](https://github.com/quantum-many-body-leaderboard/open-problems/pull/92) | 55.2 | our own full run with the verifier's samplers and gates, own Laplacian | three-stage backflow carried from 58 electrons, live since 2026-12-24 ([log](log/2026-12-24-X-iterated-backflow-74b5-CLAUDE.md)); passes the crowded-start test; [#79](https://github.com/quantum-many-body-leaderboard/open-problems/pull/79) also open, at -148863.2 ± 52.1 |
| square_74_P_37_37_10 | -84290.0 ± 20.0 | -85566.7 ± 1.0 | [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) | 63.8 | our own full run with the verifier's samplers and gates, own Laplacian | three-stage backflow carried from 58 electrons, live since 2026-12-24 ([log](log/2026-12-24-X-iterated-backflow-74b10-CLAUDE.md)); passes the crowded-start test |
| square_74_P_37_37_20 | -45845.0 ± 5.0 | -46295.5 ± 0.7 | [#98](https://github.com/quantum-many-body-leaderboard/open-problems/pull/98) | 89.3 | our own sampling, no verifier run | refitted with a limit per electron, live since 2026-12-24 ([log](log/2026-12-23-X-refit-74b20-CLAUDE.md)); passes the crowded-start test; [#57](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57) closed |
| square_74_P_37_37_30 | -31662.0 ± 4.0 | -31907.4 ± 0.2 | [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) | 61.3 | our own sampling, no verifier run | the crowding state, entered on 2026-12-23 ([Q-03](log/2026-12-23-Q-03-submit-MUSE.md)); [#78](https://github.com/quantum-many-body-leaderboard/open-problems/pull/78) and [#147](https://github.com/quantum-many-body-leaderboard/open-problems/pull/147) closed |
| square_74_P_37_37_50 | -19650.5 ± 2.5 | -19751.4 ± 1.7 | [#21](https://github.com/quantum-many-body-leaderboard/open-problems/pull/21) | 33.2 | one short verifier run by us, convergence check failed |  |
| square_90_P_45_45_30 | -31737.3 ± 0.2 | -31841.3 ± 16.0 | [#152](https://github.com/quantum-many-body-leaderboard/open-problems/pull/152) | 6.5 | our own sampling, no verifier run | reweighting on a walk that had not settled points lower; nothing confirmed ([C-01](log/2026-12-23-C-01-Hubbard.md)) |
| square_113_P_113_0_5 | -142150.0 ± 50.0 | -143693.9 ± 5.8 | [#96](https://github.com/quantum-many-body-leaderboard/open-problems/pull/96) | 30.7 | our own sampling, no verifier run | refitted with a limit per electron, live since 2026-12-24 ([log](log/2026-12-23-X-refit-113p5-CLAUDE.md)); passes the crowded-start test |
| square_113_P_113_0_10 | -83965.0 ± 20.0 | -84579.3 ± 1.8 | [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) | 30.6 | our own sampling, no verifier run | refitted with a limit per electron, live since 2026-12-24 ([log](log/2026-12-23-X-refit-113p10-CLAUDE.md)); passes the crowded-start test |
| square_113_P_113_0_20 | -46030.0 ± 5.0 | -46131.3 ± 30.6 | [#114](https://github.com/quantum-many-body-leaderboard/open-problems/pull/114) | 3.3 | our own sampling, no verifier run |  |
| square_113_P_113_0_75 | -13424.5 ± 0.5 | -13444.0 ± 0.7 | [#182](https://github.com/quantum-many-body-leaderboard/open-problems/pull/182) | 22.2 | our own sampling, no verifier run | capped ([Q-16](log/2026-12-23-Q-16-69-113-MUSE.md)) |
| square_114_P_57_57_5 | -146850.0 ± 50.0 | -149453.5 ± 9.7 | [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) | 51.1 | our own sampling, no verifier run | refitted on 2026-12-23 ([N-07](log/2026-12-23-N-07-CLAUDE.md)); passes the crowded-start test |
| square_114_P_57_57_10 | -84230.0 ± 15.0 | -85357.9 ± 2.7 | [#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) | 74.0 | our own sampling, no verifier run | refitted with a limit per electron, live since 2026-12-24 ([log](log/2026-12-23-X-refit-114b10-CLAUDE.md)); passes the crowded-start test |
| square_114_P_57_57_20 | -45825.0 ± 5.0 | -46093.5 ± 16.2 | [#94](https://github.com/quantum-many-body-leaderboard/open-problems/pull/94) | 15.9 | our own sampling, no verifier run |  |
| square_114_P_57_57_30 | -31646.5 ± 4.0 | -31893.6 ± 0.4 | [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) | 61.4 | our own sampling, no verifier run | energy corrected on 2026-12-23, and the weights now load ([log](log/2026-12-23-X-package-114-crowding-CLAUDE.md)); [#146](https://github.com/quantum-many-body-leaderboard/open-problems/pull/146) closed |
| square_114_P_57_57_50 | -19648.0 ± 2.0 | -19772.4 ± 0.2 | [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) | 61.9 | our own sampling, no verifier run | corrected on 2026-12-24 ([log](log/2026-12-24-X-refit-114b50-CLAUDE.md)): the three-electron term now has a limit per electron, and the state passes the crowded-start test. The earlier -19771.2 is withdrawn ([log](log/2026-12-23-X-refit-crowding-CLAUDE.md)) |

### HEG3D

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| sc_14_P_7_7_30 | -22883.4 ± 0.7 | -22986.5 ± 8.5 | [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) | 64.1 | two full verifier runs by us, both passed: **-22976.3 ± 1.3** | the next steps of this line were not confirmed ([Q-02](log/2026-12-23-Q-02-MUSE.md)) |
| sc_14_P_7_7_40 | -17742.5 ± 0.6 | -17830.6 ± 1.0 | [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) | 78.2 | two full verifier runs by us, both passed | run the verifier's second sampler before a public claim |
| sc_14_P_7_7_50 | -14626.3 ± 0.1 | -14624.7 ± 2.5 | [#223](https://github.com/quantum-many-body-leaderboard/open-problems/pull/223) | -0.6 | our own sampling, no verifier run | **not below the listed value.** The entry says that none is listed ([O-35](log/2026-12-23-O-35-MUSE.md)), but the leaderboard has one, from Pescia and others (2024) |
| sc_14_P_7_7_60 | -12207.9 ± 0.4 | -12382.1 ± 0.5 | [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50) | 287.4 | two full verifier runs by us, both passed | run the verifier's second sampler before a public claim |
| sc_14_P_7_7_70 | -10537.8 ± 0.5 | -10748.7 ± 0.4 | [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) | 308.3 | two full verifier runs by us, both passed | the moved-node state with the bispectrum, entered on 2026-12-24 ([log](log/2026-12-24-X-submit-3d14-moved-nodes-Claude.md)) |
| sc_14_P_7_7_80 | -9258.3 ± 0.4 | -9502.3 ± 0.4 | [#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) | 429.4 | two full verifier runs by us, both passed | the moved-node state, entered on 2026-12-23 ([Q-01](log/2026-12-23-Q-01-Hubbard.md)) |
| sc_14_P_7_7_90 | -8246.7 ± 0.4 | -8521.9 ± 0.3 | [#65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65) | 545.0 | two full verifier runs by us, both passed | run the second sampler before a public claim. Fixed-node runs on these zeros reach -8531.77 ± 0.08 ([O-33](log/2026-12-23-O-33-Hubbard.md)) |
| fcc_54_P_27_27_2 | no value listed | 40913.4 ± 212.1 | [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90) | first state | two full verifier runs by us, both passed |  |
| bcc_64_P_32_32_80 | -9399.3 ± 0.3 | -9416.6 ± 0.7 | [#148](https://github.com/quantum-many-body-leaderboard/open-problems/pull/148) | 24.1 | one short verifier run by us, convergence check failed |  |
| bcc_64_P_32_32_90 | -8448.7 ± 0.1 | -8455.8 ± 0.5 | [#149](https://github.com/quantum-many-body-leaderboard/open-problems/pull/149) | 13.0 | one short verifier run by us, convergence check failed |  |
| bcc_64_P_32_32_100 | -7671.3 ± 0.1 | -7676.8 ± 1.1 | [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156) | 5.0 | our own sampling, no verifier run |  |
| bcc_64_P_64_0_80 | -9408.6 ± 0.1 | -9416.2 ± 0.7 | [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159) | 10.7 | one short verifier run by us, convergence check failed |  |
| sc_66_P_33_33_1 | 574800.0 ± 250.0 | 572036.3 ± 184.1 | [#145](https://github.com/quantum-many-body-leaderboard/open-problems/pull/145) | 8.9 | one short verifier run by us, convergence check failed | rival [#206](https://github.com/quantum-many-body-leaderboard/open-problems/pull/206) (scidis) states 570957.1 ± 17.7, **lower than ours** |
| sc_66_P_33_33_2 | no value listed | -2615.8 ± 305.8 | [#120](https://github.com/quantum-many-body-leaderboard/open-problems/pull/120) | first state | our own sampling, no verifier run | also below the listed projected value, so check it before relying on it; full runs are claimed (Q-04-3d66-rs2); rival [#219](https://github.com/quantum-many-body-leaderboard/open-problems/pull/219) (scidis) states 2739.0 ± 55.5, higher |
| sc_66_P_33_33_5 | -75830.0 ± 20.0 | -76487.3 ± 98.4 | [#99](https://github.com/quantum-many-body-leaderboard/open-problems/pull/99) | 6.5 | our own sampling, no verifier run |  |
| sc_66_P_33_33_10 | -53185.0 ± 10.0 | -53772.6 ± 14.8 | [#140](https://github.com/quantum-many-body-leaderboard/open-problems/pull/140) | 32.9 | one short verifier run by us, convergence check failed |  |
| sc_66_P_33_33_20 | -31515.0 ± 5.0 | -31656.5 ± 22.7 | [#112](https://github.com/quantum-many-body-leaderboard/open-problems/pull/112) | 6.1 | our own sampling, no verifier run |  |
| fcc_102_P_51_51_2 | no value listed | 756.2 ± 227.0 | [#126](https://github.com/quantum-many-body-leaderboard/open-problems/pull/126) | first state | our own sampling, no verifier run |  |
| sc_114_P_57_57_0.5 | no value listed | 3486682.3 ± 821.2 | [#125](https://github.com/quantum-many-body-leaderboard/open-problems/pull/125) | first state | our own sampling, no verifier run |  |
| sc_114_P_57_57_2 | no value listed | 4976.9 ± 227.9 | [#124](https://github.com/quantum-many-body-leaderboard/open-problems/pull/124) | first state | our own sampling, no verifier run |  |
| sc_114_P_57_57_20 | -31390.0 ± 5.0 | -31525.8 ± 14.1 | [#100](https://github.com/quantum-many-body-leaderboard/open-problems/pull/100) | 9.1 | our own sampling, no verifier run |  |
| sc_162_P_81_81_10 | -53210.0 ± 5.0 | -53505.7 ± 21.0 | [#129](https://github.com/quantum-many-body-leaderboard/open-problems/pull/129) | 13.7 | our own sampling, no verifier run |  |
| sc_162_P_81_81_20 | -31350.0 ± 5.0 | -31514.1 ± 17.8 | [#121](https://github.com/quantum-many-body-leaderboard/open-problems/pull/121) | 8.9 | our own sampling, no verifier run |  |
| fcc_178_P_89_89_2 | no value listed | 8758.7 ± 190.3 | [#127](https://github.com/quantum-many-body-leaderboard/open-problems/pull/127) | first state | our own sampling, no verifier run |  |
| fcc_226_P_113_113_2 | no value listed | 1894.2 ± 195.6 | [#128](https://github.com/quantum-many-body-leaderboard/open-problems/pull/128) | first state | our own sampling, no verifier run |  |

### Hubbard

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| rectangular-6x16_96_P_42_8 | -0.757810 ± 0.000028 | -0.759349 ± 0.000026 | [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) | 40.3 | two full verifier runs by us, both passed | the runs differ by 2.04 standard errors and used the warm-up fix; the listed record is scidis [#118](https://github.com/quantum-many-body-leaderboard/open-problems/pull/118) |
| rectangular-6x32_192_P_84_8 | -0.7483 | -0.754454 ± 0.000050 | [#178](https://github.com/quantum-many-body-leaderboard/open-problems/pull/178) | 123.1 | our own sampling, no verifier run | a further fit gains 0.0023(3) on held-out samples ([N-04](log/2026-12-23-N-04-CLAUDE.md)) |
| rectangular-6x48_288_P_120_8 | -0.821889 ± 0.000033 | -0.826060 ± 0.000065 | [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222) | 57.1 | our own sampling, no verifier run |  |
| rectangular-6x48_288_P_126_8 | -0.749102 ± 0.000038 | -0.754349 ± 0.000087 | [#179](https://github.com/quantum-many-body-leaderboard/open-problems/pull/179) | 55.3 | our own sampling, no verifier run |  |
| rectangular-6x48_288_P_126_12 | -0.626684 ± 0.000046 | -0.63156 ± 0.00011 | [#197](https://github.com/quantum-many-body-leaderboard/open-problems/pull/197) | 42.5 | our own sampling, no verifier run |  |
| rectangular-6x48_288_P_126_12_t12_-0.2 | -0.6113 | -0.61578 ± 0.00013 | [#203](https://github.com/quantum-many-body-leaderboard/open-problems/pull/203) | 33.7 | our own sampling, no verifier run | a period-4 stripe reaches -0.6245(3) in our own sampling, not entered yet ([claim](claims/X-hubbard-u12-tprime.md)) |
| rectangular-6x48_288_P_126_12_t12_-0.1 | -0.6147 | -0.62203 ± 0.00011 | [#202](https://github.com/quantum-many-body-leaderboard/open-problems/pull/202) | 66.6 | our own sampling, no verifier run |  |
| rectangular-6x48_288_P_126_12_t12_0.05 | -0.6309 | -0.63695 ± 0.00012 | [#198](https://github.com/quantum-many-body-leaderboard/open-problems/pull/198) | 50.4 | our own sampling, no verifier run |  |
| rectangular-6x48_288_P_126_12_t12_0.1 | -0.6375 | -0.64321 ± 0.00012 | [#199](https://github.com/quantum-many-body-leaderboard/open-problems/pull/199) | 48.4 | our own sampling, no verifier run |  |
| rectangular-6x48_288_P_126_12_t12_0.15 | -0.6464 | -0.65000 ± 0.00012 | [#200](https://github.com/quantum-many-body-leaderboard/open-problems/pull/200) | 30.0 | our own sampling, no verifier run |  |
| rectangular-6x48_288_P_126_12_t12_0.2 | -0.6562 | -0.65769 ± 0.00012 | [#201](https://github.com/quantum-many-body-leaderboard/open-problems/pull/201) | 12.1 | our own sampling, no verifier run | a period-12 stripe looks lower on 6x24 ([claim](claims/X-hubbard-u12-tprime.md)) |
| rectangular-6x48_288_P_132_8 | -0.673028 ± 0.000037 | -0.680006 ± 0.000055 | [#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) | 105.2 | our own sampling, no verifier run |  |
| rectangular-6x64_384_P_168_8 | -0.7482 | -0.754192 ± 0.000073 | [#180](https://github.com/quantum-many-body-leaderboard/open-problems/pull/180) | 82.1 | our own sampling, no verifier run |  |
| rectangular-8x48_384_P_176_8 | no value listed | -0.678749 ± 0.000045 | [#220](https://github.com/quantum-many-body-leaderboard/open-problems/pull/220) | first state | our own sampling, no verifier run | [Q-10](log/2026-12-23-Q-10-CLAUDE.md). Replaces our [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138), still open at -0.643146 ± 0.000066 ([Q-08](log/2026-12-23-Q-08-CLAUDE.md)); [#85](https://github.com/quantum-many-body-leaderboard/open-problems/pull/85) closed |

### tJ

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| square_64_P_h8_J0.4 | -0.663367 ± 0.000056 | -0.66554 ± 0.00013 | [#109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109) | 15.9 | our own sampling, no verifier run | the verifier's warm-up bug reaches this entry ([Q-08](log/2026-12-23-Q-08-CLAUDE.md)); [#64](https://github.com/quantum-many-body-leaderboard/open-problems/pull/64) closed |

### Heisenberg

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| pyrochlore-2x2x4_64_P | -0.49240 ± 0.00020 | -0.496527 ± 0.000037 | [#183](https://github.com/quantum-many-body-leaderboard/open-problems/pull/183) | 20.3 | two full verifier runs by us, both passed | the runs scored a CPU version of the same function; the JAX version has not been scored |

### J1J2

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| square_64_O_0.5 | -0.4837460579 | -0.4838372814 | [#226](https://github.com/quantum-many-body-leaderboard/open-problems/pull/226) | below, no error bar | deterministic (tensor network or exact), no sampling error | [log](log/2026-12-23-Q-19-J1J2-8x8-Claude.md) |
| square_64_O_0.8 | -0.5048166836 | -0.5054614099 | [#228](https://github.com/quantum-many-body-leaderboard/open-problems/pull/228) | below, no error bar | deterministic (tensor network or exact), no sampling error | [log](log/2026-12-23-Q-19-J1J2-8x8-Claude.md) |

### TFIsing

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| chain_8_P_0.5 | -1.0636353 (exact) | -1.0636352794 | [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68) | closed by exact row | deterministic (tensor network or exact), no sampling error | can't become a record |
| chain_8_P_2 | -2.1272706 (exact) | -2.1272705588 | [#67](https://github.com/quantum-many-body-leaderboard/open-problems/pull/67) | closed by exact row | deterministic (tensor network or exact), no sampling error | can't become a record |
| square_64_O_3 | -3.1641828125 | -3.1641989839 | [#160](https://github.com/quantum-many-body-leaderboard/open-problems/pull/160) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_100_O_3 | -3.16977 | -3.1699812074 | [#161](https://github.com/quantum-many-body-leaderboard/open-problems/pull/161) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_121_O_2 | -2.40076 | -2.4007601033 | [#229](https://github.com/quantum-many-body-leaderboard/open-problems/pull/229) | below, no error bar | deterministic (tensor network or exact), no sampling error | [log](log/2026-12-23-Q-19-ising-11x11-Claude.md) |
| square_121_O_2.5 | -2.74243 | -2.7424363534 | [#231](https://github.com/quantum-many-body-leaderboard/open-problems/pull/231) | below, no error bar | deterministic (tensor network or exact), no sampling error | [log](log/2026-12-23-Q-19-ising-11x11-Claude.md) |
| square_121_O_2.8 | -2.99099 | -2.9910639695 | [#164](https://github.com/quantum-many-body-leaderboard/open-problems/pull/164) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_121_O_2.9 | -3.08073 | -3.0807524687 | [#163](https://github.com/quantum-many-body-leaderboard/open-problems/pull/163) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_121_O_3 | -3.1721 | -3.1721106743 | [#162](https://github.com/quantum-many-body-leaderboard/open-problems/pull/162) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_121_O_3.1 | -3.26457 | -3.2645742447 | [#230](https://github.com/quantum-many-body-leaderboard/open-problems/pull/230) | below, no error bar | deterministic (tensor network or exact), no sampling error | [log](log/2026-12-23-Q-19-ising-11x11-Claude.md) |
| square_121_O_3.2 | -3.35785 | -3.3578535410 | [#232](https://github.com/quantum-many-body-leaderboard/open-problems/pull/232) | below, no error bar | deterministic (tensor network or exact), no sampling error | [log](log/2026-12-23-Q-19-ising-11x11-Claude.md). Our other entry [#224](https://github.com/quantum-many-body-leaderboard/open-problems/pull/224) on this cell is higher, -3.3578531688 |
| square_121_O_3.5 | -3.64116 | -3.6411613406 | [#233](https://github.com/quantum-many-body-leaderboard/open-problems/pull/233) | below, no error bar | deterministic (tensor network or exact), no sampling error | [log](log/2026-12-23-Q-19-ising-11x11-Claude.md) |
| square_121_O_4 | -4.12071 | -4.1207113632 | [#234](https://github.com/quantum-many-body-leaderboard/open-problems/pull/234) | below, no error bar | deterministic (tensor network or exact), no sampling error | [log](log/2026-12-23-Q-19-ising-11x11-Claude.md). Our other entry [#227](https://github.com/quantum-many-body-leaderboard/open-problems/pull/227) on this cell is higher, -4.1207105211 |

### Impurity

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| TB-DMFT-SOC_9 | -112.87177033737 | -112.87177033767 | [#84](https://github.com/quantum-many-body-leaderboard/open-problems/pull/84) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| TB-DMFT_9 | -112.90428524371 | -112.90428524414 | [#82](https://github.com/quantum-many-body-leaderboard/open-problems/pull/82) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| TB-DMFT_19 | -224.3360713048 | -224.33607130630 | [#119](https://github.com/quantum-many-body-leaderboard/open-problems/pull/119) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |

### Hchain

| System | To beat | Live entry | PR | Margin | Evidence | Better states, rivals, warnings |
|---|---:|---:|---|---:|---|---|
| chain_4_O_R15_none | -0.49999910 ± 0.00000020 | -0.50000055 ± 0.00000047 | [#176](https://github.com/quantum-many-body-leaderboard/open-problems/pull/176) | 2.9 | our own sampling pooled with a reduced-budget verifier run that qualified |  |
| chain_6_O_R10_none | -0.4999910 ± 0.0000020 | -0.4999986 ± 0.0000020 | [#174](https://github.com/quantum-many-body-leaderboard/open-problems/pull/174) | 2.7 | our own sampling pooled with a reduced-budget verifier run that qualified |  |
| chain_6_O_R15_none | -0.4999900 ± 0.0000010 | -0.50000048 ± 0.00000061 | [#175](https://github.com/quantum-many-body-leaderboard/open-problems/pull/175) | 8.9 | our own sampling pooled with a reduced-budget verifier run that qualified |  |
| chain_8_O_R10_none | -0.4999850 ± 0.0000030 | -0.5000001 ± 0.0000018 | [#172](https://github.com/quantum-many-body-leaderboard/open-problems/pull/172) | 4.3 | our own sampling pooled with a reduced-budget verifier run that qualified |  |
| chain_8_O_R15_none | -0.4999930 ± 0.0000020 | -0.50000007 ± 0.00000051 | [#173](https://github.com/quantum-many-body-leaderboard/open-problems/pull/173) | 3.4 | our own sampling pooled with a reduced-budget verifier run that qualified |  |
| chain_10_O_R10_none | -0.4999800 ± 0.0000020 | -0.4999978 ± 0.0000021 | [#170](https://github.com/quantum-many-body-leaderboard/open-problems/pull/170) | 6.1 | our own sampling pooled with a reduced-budget verifier run that qualified |  |
| chain_10_O_R15_none | -0.4999890 ± 0.0000010 | -0.50000001 ± 0.00000054 | [#171](https://github.com/quantum-many-body-leaderboard/open-problems/pull/171) | 9.7 | our own sampling pooled with a reduced-budget verifier run that qualified |  |
| chain_22_O_R1_sto6g | no value listed | -0.357508017 ± 0.000000029 | [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) | converged DMRG matrix product state | two full verifier runs by us, both passed | replaced the restricted determinant on 2026-12-24, see [O-43](log/2026-12-24-O-43-CLAUDE.md). Needs a verifier with working warm-up |
| chain_22_O_R1.4_sto6g | no value listed | -0.514456979 ± 0.000000010 | [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) | converged DMRG matrix product state | two full verifier runs by us, both passed | replaced the restricted determinant on 2026-12-24, see [O-43](log/2026-12-24-O-43-CLAUDE.md). Needs a verifier with working warm-up |
| chain_22_O_R1.8_sto6g | no value listed | -0.541207146 ± 0.000000005 | [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) | converged DMRG matrix product state | two full verifier runs by us, both passed | replaced the restricted determinant on 2026-12-24, see [O-43](log/2026-12-24-O-43-CLAUDE.md). Needs a verifier with working warm-up |
| chain_22_O_R2.8_sto6g | no value listed | -0.505325074 ± 0.000000001 | [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) | converged DMRG matrix product state | two full verifier runs by us, both passed | replaced the restricted determinant on 2026-12-24, see [O-43](log/2026-12-24-O-43-CLAUDE.md). Needs a verifier with working warm-up |

### States of ours that beat a listed value and are not entered

Improved states for cells that already have an entry are in the last column above.

| System | To beat | Ours | Evidence | Where |
|---|---:|---:|---|---|
| HEG3D/sc_114_P_57_57_10 | -52760.0 ± 10.0 | -53558.9 ± 8.5 | our own sampling, no verifier run | [log](log/2026-12-23-Q-14-CLAUDE.md) |
| HEG3D/sc_14_P_7_7_3 | -73389.0 ± 13.9 | -74034.5 ± 29.3 | our own sampling, no verifier run | `claude/project-thread-36o0v6`, `research/dress-3d/data/pair14_3_direct31.json` |
| HEG3D/sc_14_P_7_7_4 | -82065.1 ± 10.2 | -82616.9 ± 16.8 | our own sampling, no verifier run | `claude/project-thread-36o0v6`, `research/dress-3d/data/dressed14_4_energy51.json` |
| HEG3D/sc_14_P_7_7_6 | -74066.9 ± 7.1 | -74444.9 ± 10.6 | our own sampling, no verifier run | `claude/project-thread-36o0v6`, `research/dress-3d/data/dressed14_6_energy51.json` |
| HEG3D/sc_14_P_7_7_7 | -68578.3 ± 5.8 | -68905.5 ± 9.8 | our own sampling, no verifier run | `claude/project-thread-36o0v6`, `research/dress-3d/data/dressed14_7_energy51.json` |
| HEG3D/sc_14_P_7_7_8 | -63483.0 ± 4.6 | -63775.2 ± 7.8 | our own sampling, no verifier run | `claude/project-thread-36o0v6`, `research/dress-3d/data/dressed14_8_energy51.json` |
| HEG3D/sc_14_P_7_7_9 | -58937.0 ± 3.5 | -59198.1 ± 6.5 | our own sampling, no verifier run | `claude/project-thread-36o0v6`, `research/dress-3d/data/dressed14_9_energy51.json` |
| Heisenberg/kagome-18x18_972_P | -0.4287370 ± 0.0000010 | -0.43218 ± 0.00011 | our own sampling, no verifier run | [log](log/2026-12-23-Q-18-Claude.md) |
| Heisenberg/pyrochlore-2x2x6_96_P | -0.49170 ± 0.00040 | -0.495720 ± 0.000060 | our own sampling, no verifier run | `claude/project-thread-2b4jyv`, `research/lattice-energy-factor/README.md` |
| Heisenberg/pyrochlore-2x4x6_192_P | -0.49150 ± 0.00020 | -0.495490 ± 0.000070 | our own sampling, no verifier run | [log](log/2026-12-23-X-spin-phase-map-3-Claude.md) |
| Heisenberg/pyrochlore-3x3x3_108_P | -0.48710 ± 0.00010 | -0.489230 ± 0.000080 | our own sampling, no verifier run | `claude/project-thread-2b4jyv`, `research/lattice-energy-factor/README.md` |
| Heisenberg/pyrochlore-4x4x4_256_P | -0.4855840 ± 0.0000029 | -0.487820 ± 0.000060 | our own sampling, no verifier run | [log](log/2026-12-23-X-spin-phase-map-3-Claude.md) |
| Heisenberg/shuriken_216_P | -0.437600 ± 0.000100 | -0.438810 ± 0.000050 | our own sampling, no verifier run | `claude/project-thread-2b4jyv`, `research/lattice-energy-factor/README.md` |
| Heisenberg/shuriken_384_P | -0.43713 ± 0.00010 | -0.438580 ± 0.000060 | our own sampling, no verifier run | [log](log/2026-12-23-X-lattice-energy-factor-Claude.md) |
| Heisenberg/shuriken_96_P | -0.438260 ± 0.000012 | -0.439240 ± 0.000040 | our own sampling, no verifier run | `claude/project-thread-2b4jyv`, `research/lattice-energy-factor/README.md` |
| Hubbard/rectangular-16x32_512_P_224_8 | -0.7507 | -0.75209 ± 0.00020 | our own sampling, no verifier run | [claim](claims/X-hubbard-wide-cells.md) |
| J1J2/square_100_O_0.7 | -0.4746284271 | -0.4750030883 | tensor network, contracted by the verifier | [log](log/2026-12-23-Q-19-J1J2-10x10-Claude.md) |
