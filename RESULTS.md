# Best result per system

Four kinds of number are kept apart here. Don't mix them in a comparison.

1. **Official**: measured by the leaderboard's own verifier on its own hardware.
2. **Our verifier runs**: we ran the official scoring code ourselves.
3. **Our own sampling**: an estimate from our scripts, sometimes reweighted from another state's samples.
4. **Research only**: numbers in the research notes that were never submitted.

## Official results from this account

**None of the 102 pull requests has been officially measured yet.** 94 are open and 8 were closed in favour of our own later entries.

What the official data does contain from this account is exact rows, submitted through the main QMBL repository and accepted: 17 Holstein chains, 5 small spin systems, 2 small Hubbard clusters, the 6x6 J1-J2 cell at J2 = 0.35, and further small chains (including the 8-site Ising chains).

## Evidence behind the 93 open entries

| Evidence | Open PRs |
|---|---:|
| two full-budget verifier runs by us, both passed | 4 |
| one longer verifier run by us, qualified with warnings | 1 |
| deterministic (tensor network or exact), no sampling error | 10 |
| one short verifier run by us, convergence check failed | 39 |
| our own sampling, no verifier run | 39 |

([#88](https://github.com/quantum-many-body-leaderboard/open-problems/pull/88) is a schema change, not an entry.)

## Every system with an entry

HEG energies are in µHa per electron, with rs the last number in the name. Other energies are per site, and Impurity energies are totals. "To beat" is the best variational value in the official data on 2026-12-22. "Margin" is in combined standard errors, and the leaderboard asks for more than 2. A large margin from weak evidence is still weak evidence.

### HEG2D

| System | To beat | Best open entry | PR | Margin | Evidence | Other PRs, better research |
|---|---:|---:|---|---:|---|---|
| square_18_P_9_9_0.1 | no value listed | 40269110.3 ± 12433.1 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full-budget verifier runs by us, both passed |  |
| square_18_P_9_9_0.5 | no value listed | 607083.9 ± 2486.6 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full-budget verifier runs by us, both passed |  |
| square_18_P_9_9_1 | no value listed | -161879.2 ± 1243.3 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full-budget verifier runs by us, both passed |  |
| square_18_P_9_9_2 | no value listed | -197294.9 ± 621.7 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full-budget verifier runs by us, both passed |  |
| square_21_P_21_0_20 | -46456.4 ± 0.3 | -46487.0 ± 3.7 | [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) | 8.2 | one short verifier run by us, convergence check failed |  |
| square_21_P_21_0_30 | -32017.1 ± 0.3 | -32049.7 ± 3.3 | [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) | 9.7 | our own sampling, no verifier run |  |
| square_21_P_21_0_40 | -24462.7 ± 0.2 | -24497.2 ± 2.3 | [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) | 14.9 | one short verifier run by us, convergence check failed | [#26](https://github.com/quantum-many-body-leaderboard/open-problems/pull/26) closed |
| square_21_P_21_0_75 | -13457.0 ± 1.0 | -13496.0 ± 1.1 | [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16) | 26.1 | two full-budget verifier runs by us passed on 2026-12-19 (the entry still quotes an earlier short run) |  |
| square_26_P_13_13_0.1 | no value listed | 45983769.3 ± 11851.7 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full-budget verifier runs by us, both passed |  |
| square_26_P_13_13_0.5 | no value listed | 868744.9 ± 2370.3 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full-budget verifier runs by us, both passed |  |
| square_26_P_13_13_5 | -149486.3 ± 2.9 | -149662.4 ± 50.2 | [#130](https://github.com/quantum-many-body-leaderboard/open-problems/pull/130) | 3.5 | one short verifier run by us, convergence check failed |  |
| square_26_P_13_13_10 | -85336.2 ± 1.4 | -85510.7 ± 18.4 | [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45) | 9.4 | one short verifier run by us, convergence check failed |  |
| square_26_P_13_13_20 | -46234.3 ± 0.7 | -46346.0 ± 9.0 | [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) | 12.3 | our own sampling, no verifier run |  |
| square_26_P_13_13_30 | -31849.9 ± 0.4 | -31962.1 ± 1.4 | [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) | 77.5 | one 32,768-sample verifier run by us, qualified with warnings; 1 of 8 compressed starts stayed trapped |  |
| square_26_P_13_13_50 | -19659.0 ± 4.0 | -19825.1 ± 1.4 | [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) | 39.1 | one short verifier run by us, convergence check failed |  |
| square_37_P_37_0_5 | -143730.0 ± 40.0 | -144666.1 ± 15.8 | [#131](https://github.com/quantum-many-body-leaderboard/open-problems/pull/131) | 21.8 | one short verifier run by us, convergence check failed |  |
| square_37_P_37_0_10 | -84641.2 ± 1.7 | -84833.7 ± 35.8 | [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) | 5.4 | our own sampling, no verifier run |  |
| square_37_P_37_0_20 | -46282.7 ± 0.4 | -46324.0 ± 3.7 | [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47) | 11.0 | one short verifier run by us, convergence check failed |  |
| square_37_P_37_0_30 | -31909.5 ± 0.3 | -31957.4 ± 3.3 | [#40](https://github.com/quantum-many-body-leaderboard/open-problems/pull/40) | 14.3 | our own sampling, no verifier run |  |
| square_37_P_37_0_40 | -24378.5 ± 4.0 | -24452.8 ± 1.8 | [#17](https://github.com/quantum-many-body-leaderboard/open-problems/pull/17) | 16.9 | one short verifier run by us, convergence check failed |  |
| square_37_P_37_0_75 | -13438.0 ± 0.5 | -13481.6 ± 0.9 | [#22](https://github.com/quantum-many-body-leaderboard/open-problems/pull/22) | 42.6 | one short verifier run by us, convergence check failed |  |
| square_42_P_21_21_0.1 | no value listed | 42301661.7 ± 8613.2 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full-budget verifier runs by us, both passed |  |
| square_42_P_21_21_0.5 | no value listed | 709645.7 ± 1722.6 | [#86](https://github.com/quantum-many-body-leaderboard/open-problems/pull/86) | first state | two full-budget verifier runs by us, both passed |  |
| square_42_P_21_21_5 | -149635.0 ± 3.9 | -150164.4 ± 45.4 | [#142](https://github.com/quantum-many-body-leaderboard/open-problems/pull/142) | 11.6 | one short verifier run by us, convergence check failed |  |
| square_42_P_21_21_10 | -85442.5 ± 0.8 | -85525.0 ± 31.2 | [#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93) | 2.6 | our own sampling, no verifier run |  |
| square_42_P_21_21_20 | -46235.3 ± 0.5 | -46315.0 ± 8.5 | [#48](https://github.com/quantum-many-body-leaderboard/open-problems/pull/48) | 9.4 | our own sampling, no verifier run |  |
| square_42_P_21_21_30 | -31840.9 ± 0.4 | -31923.5 ± 5.0 | [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) | 16.5 | our own sampling, no verifier run |  |
| square_42_P_21_21_50 | -19654.0 ± 3.0 | -19785.3 ± 1.9 | [#20](https://github.com/quantum-many-body-leaderboard/open-problems/pull/20) | 37.1 | one short verifier run by us, convergence check failed (the full-budget runs in the older notes scored the withdrawn uncapped state) | [#18](https://github.com/quantum-many-body-leaderboard/open-problems/pull/18) closed |
| square_57_P_57_0_5 | -142250.0 ± 50.0 | -143908.3 ± 149.9 | [#110](https://github.com/quantum-many-body-leaderboard/open-problems/pull/110) | 10.5 | our own sampling, no verifier run | [#132](https://github.com/quantum-many-body-leaderboard/open-problems/pull/132) closed |
| square_57_P_57_0_10 | -83900.0 ± 50.0 | -84462.3 ± 60.2 | [#54](https://github.com/quantum-many-body-leaderboard/open-problems/pull/54) | 7.2 | our own sampling, no verifier run |  |
| square_57_P_57_0_20 | -46070.0 ± 25.0 | -46213.8 ± 4.1 | [#66](https://github.com/quantum-many-body-leaderboard/open-problems/pull/66) | 5.7 | one short verifier run by us, convergence check failed |  |
| square_57_P_57_0_30 | -31825.0 ± 5.0 | -31885.8 ± 3.7 | [#133](https://github.com/quantum-many-body-leaderboard/open-problems/pull/133) | 9.8 | one short verifier run by us, convergence check failed |  |
| square_57_P_57_0_40 | -24360.0 ± 5.0 | -24417.3 ± 9.0 | [#115](https://github.com/quantum-many-body-leaderboard/open-problems/pull/115) | 5.5 | our own sampling, no verifier run |  |
| square_58_P_29_29_1 | -201450.0 ± 250.0 | -204364.7 ± 217.4 | [#134](https://github.com/quantum-many-body-leaderboard/open-problems/pull/134) | 8.8 | one short verifier run by us, convergence check failed |  |
| square_58_P_29_29_5 | -148800.0 ± 50.0 | -149059.4 ± 41.3 | [#135](https://github.com/quantum-many-body-leaderboard/open-problems/pull/135) | 4.0 | one short verifier run by us, convergence check failed | **A lower published value exists:** -149511.1 ± 0.5 ([Drummond and Needs 2009](library/papers/drummond-2009-fermi-fluid.md)). The leaderboard does not list it. |
| square_58_P_29_29_10 | -85000.0 ± 10.0 | -85253.8 ± 15.4 | [#76](https://github.com/quantum-many-body-leaderboard/open-problems/pull/76) | 13.8 | one short verifier run by us, convergence check failed |  |
| square_58_P_29_29_20 | -46125.0 ± 10.0 | -46226.9 ± 6.3 | [#75](https://github.com/quantum-many-body-leaderboard/open-problems/pull/75) | 8.6 | one short verifier run by us, convergence check failed |  |
| square_58_P_29_29_30 | -31654.5 ± 3.0 | -31842.2 ± 5.2 | [#74](https://github.com/quantum-many-body-leaderboard/open-problems/pull/74) | 31.5 | one short verifier run by us, convergence check failed |  |
| square_58_P_29_29_50 | -19650.5 ± 2.5 | -19773.3 ± 1.9 | [#19](https://github.com/quantum-many-body-leaderboard/open-problems/pull/19) | 38.8 | one short verifier run by us, convergence check failed |  |
| square_69_P_69_0_5 | -143100.0 ± 50.0 | -144298.2 ± 16.4 | [#136](https://github.com/quantum-many-body-leaderboard/open-problems/pull/136) | 22.8 | one short verifier run by us, convergence check failed | [#111](https://github.com/quantum-many-body-leaderboard/open-problems/pull/111) closed |
| square_69_P_69_0_10 | -84120.0 ± 30.0 | -84511.3 ± 18.6 | [#77](https://github.com/quantum-many-body-leaderboard/open-problems/pull/77) | 11.1 | one short verifier run by us, convergence check failed |  |
| square_69_P_69_0_20 | -46085.0 ± 5.0 | -46247.6 ± 4.2 | [#137](https://github.com/quantum-many-body-leaderboard/open-problems/pull/137) | 24.9 | one short verifier run by us, convergence check failed | [#113](https://github.com/quantum-many-body-leaderboard/open-problems/pull/113) closed |
| square_69_P_69_0_30 | -31852.5 ± 4.0 | -31903.6 ± 14.1 | [#116](https://github.com/quantum-many-body-leaderboard/open-problems/pull/116) | 3.5 | our own sampling, no verifier run |  |
| square_69_P_69_0_40 | -24375.5 ± 2.0 | -24409.2 ± 6.5 | [#151](https://github.com/quantum-many-body-leaderboard/open-problems/pull/151) | 5.0 | our own sampling, no verifier run |  |
| square_74_P_37_37_1 | -207800.0 ± 400.0 | -216403.0 ± 201.2 | [#139](https://github.com/quantum-many-body-leaderboard/open-problems/pull/139) | 19.2 | one short verifier run by us, convergence check failed |  |
| square_74_P_37_37_5 | -147350.0 ± 50.0 | -149181.5 ± 101.2 | [#92](https://github.com/quantum-many-body-leaderboard/open-problems/pull/92) | 16.2 | our own sampling, no verifier run | [#79](https://github.com/quantum-many-body-leaderboard/open-problems/pull/79) also open |
| square_74_P_37_37_10 | -84290.0 ± 20.0 | -85279.8 ± 39.0 | [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) | 22.6 | our own sampling, no verifier run |  |
| square_74_P_37_37_20 | -45845.0 ± 5.0 | -46294.6 ± 16.7 | [#98](https://github.com/quantum-many-body-leaderboard/open-problems/pull/98) | 25.8 | our own sampling, no verifier run | [#57](https://github.com/quantum-many-body-leaderboard/open-problems/pull/57) also open |
| square_74_P_37_37_30 | -31662.0 ± 4.0 | -31904.2 ± 1.6 | [#95](https://github.com/quantum-many-body-leaderboard/open-problems/pull/95) | 56.0 | our own sampling, no verifier run | [#78](https://github.com/quantum-many-body-leaderboard/open-problems/pull/78) closed; [#147](https://github.com/quantum-many-body-leaderboard/open-problems/pull/147) also open; crowding state at -31906.6 ± 2.0 (Q-03) |
| square_74_P_37_37_50 | -19650.5 ± 2.5 | -19751.4 ± 1.7 | [#21](https://github.com/quantum-many-body-leaderboard/open-problems/pull/21) | 33.2 | one short verifier run by us, convergence check failed |  |
| square_90_P_45_45_30 | -31737.3 ± 0.2 | -31841.3 ± 16.0 | [#152](https://github.com/quantum-many-body-leaderboard/open-problems/pull/152) | 6.5 | our own sampling, no verifier run |  |
| square_113_P_113_0_5 | -142150.0 ± 50.0 | -142929.6 ± 301.6 | [#96](https://github.com/quantum-many-body-leaderboard/open-problems/pull/96) | 2.6 | our own sampling, no verifier run |  |
| square_113_P_113_0_10 | -83965.0 ± 20.0 | -84270.4 ± 103.0 | [#63](https://github.com/quantum-many-body-leaderboard/open-problems/pull/63) | 2.9 | our own sampling, no verifier run |  |
| square_113_P_113_0_20 | -46030.0 ± 5.0 | -46131.3 ± 30.6 | [#114](https://github.com/quantum-many-body-leaderboard/open-problems/pull/114) | 3.3 | our own sampling, no verifier run |  |
| square_114_P_57_57_5 | -146850.0 ± 50.0 | -148466.5 ± 298.1 | [#97](https://github.com/quantum-many-body-leaderboard/open-problems/pull/97) | 5.3 | our own sampling, no verifier run |  |
| square_114_P_57_57_10 | -84230.0 ± 15.0 | -85275.8 ± 58.4 | [#56](https://github.com/quantum-many-body-leaderboard/open-problems/pull/56) | 17.3 | our own sampling, no verifier run |  |
| square_114_P_57_57_20 | -45825.0 ± 5.0 | -46093.5 ± 16.2 | [#94](https://github.com/quantum-many-body-leaderboard/open-problems/pull/94) | 15.9 | our own sampling, no verifier run |  |
| square_114_P_57_57_30 | -31646.5 ± 4.0 | -31896.1 ± 2.4 | [#141](https://github.com/quantum-many-body-leaderboard/open-problems/pull/141) | 53.4 | our own sampling, no verifier run | [#146](https://github.com/quantum-many-body-leaderboard/open-problems/pull/146) also open |
| square_114_P_57_57_50 | -19648.0 ± 2.0 | -19736.3 ± 11.0 | [#158](https://github.com/quantum-many-body-leaderboard/open-problems/pull/158) | 7.9 | our own sampling, no verifier run |  |

### HEG3D

| System | To beat | Best open entry | PR | Margin | Evidence | Other PRs, better research |
|---|---:|---:|---|---:|---|---|
| sc_14_P_7_7_30 | -22883.4 ± 0.7 | -22986.5 ± 8.5 | [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) | 12.1 | one short verifier run by us, convergence check failed | triangle and shell states save about 3 to 4 more (Q-02) |
| sc_14_P_7_7_40 | -17742.5 ± 0.6 | -17827.2 ± 5.5 | [#51](https://github.com/quantum-many-body-leaderboard/open-problems/pull/51) | 15.4 | one short verifier run by us, convergence check failed |  |
| sc_14_P_7_7_60 | -12207.9 ± 0.4 | -12384.4 ± 2.6 | [#50](https://github.com/quantum-many-body-leaderboard/open-problems/pull/50) | 67.4 | one short verifier run by us, convergence check failed |  |
| sc_14_P_7_7_70 | -10537.8 ± 0.5 | -10736.3 ± 2.9 | [#49](https://github.com/quantum-many-body-leaderboard/open-problems/pull/49) | 68.2 | one short verifier run by us, convergence check failed | nodal state in `nodes/params-14_70.npz` was 15.5 ± 0.9 lower than the previous version of this PR, which has since gained 1.7 ± 0.3 (Q-01) |
| sc_14_P_7_7_80 | -9258.3 ± 0.4 | -9489.8 ± 2.5 | [#44](https://github.com/quantum-many-body-leaderboard/open-problems/pull/44) | 92.8 | one short verifier run by us, convergence check failed | nodal state in `nodes/params-14_80.npz` is 14.3 ± 0.7 lower than the exact state in this PR (Q-01) |
| sc_14_P_7_7_90 | -8246.7 ± 0.4 | -8521.4 ± 1.5 | [#65](https://github.com/quantum-many-body-leaderboard/open-problems/pull/65) | 178.5 | one short verifier run by us, convergence check failed |  |
| fcc_54_P_27_27_2 | no value listed | 40913.4 ± 212.1 | [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90) | first state | two full-budget verifier runs by us, both passed |  |
| bcc_64_P_32_32_80 | -9399.3 ± 0.3 | -9416.6 ± 0.7 | [#148](https://github.com/quantum-many-body-leaderboard/open-problems/pull/148) | 24.1 | one short verifier run by us, convergence check failed |  |
| bcc_64_P_32_32_90 | -8448.7 ± 0.1 | -8455.8 ± 0.5 | [#149](https://github.com/quantum-many-body-leaderboard/open-problems/pull/149) | 13.0 | one short verifier run by us, convergence check failed |  |
| bcc_64_P_32_32_100 | -7671.3 ± 0.1 | -7676.8 ± 1.1 | [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156) | 5.0 | our own sampling, no verifier run |  |
| bcc_64_P_64_0_80 | -9408.6 ± 0.1 | -9416.2 ± 0.7 | [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159) | 10.7 | one short verifier run by us, convergence check failed |  |
| sc_66_P_33_33_1 | 574800.0 ± 250.0 | 572036.3 ± 184.1 | [#145](https://github.com/quantum-many-body-leaderboard/open-problems/pull/145) | 8.9 | one short verifier run by us, convergence check failed |  |
| sc_66_P_33_33_2 | no value listed | -2615.8 ± 305.8 | [#120](https://github.com/quantum-many-body-leaderboard/open-problems/pull/120) | first state | our own sampling, no verifier run |  |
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

| System | To beat | Best open entry | PR | Margin | Evidence | Other PRs, better research |
|---|---:|---:|---|---:|---|---|
| rectangular-8x48_384_P_176_8 | no value listed | -0.64771768 ± 0.00073 | [#138](https://github.com/quantum-many-body-leaderboard/open-problems/pull/138) | first state | one short verifier run by us, convergence check failed | [#85](https://github.com/quantum-many-body-leaderboard/open-problems/pull/85) closed |

### tJ

| System | To beat | Best open entry | PR | Margin | Evidence | Other PRs, better research |
|---|---:|---:|---|---:|---|---|
| square_64_P_h8_J0.4 | -0.64266 ± 8e-05 | -0.66554216 ± 0.00013 | [#109](https://github.com/quantum-many-body-leaderboard/open-problems/pull/109) | 153.9 | our own sampling, no verifier run | [#64](https://github.com/quantum-many-body-leaderboard/open-problems/pull/64) closed; competitor [#61](https://github.com/quantum-many-body-leaderboard/open-problems/pull/61) claims -0.6633667 |

### TFIsing

| System | To beat | Best open entry | PR | Margin | Evidence | Other PRs, better research |
|---|---:|---:|---|---:|---|---|
| chain_8_P_0.5 | -1.0636353 (exact) | -1.0636353 | [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68) | closed by exact row | deterministic (tensor network or exact), no sampling error |  |
| chain_8_P_2 | -2.1272706 (exact) | -2.1272706 | [#67](https://github.com/quantum-many-body-leaderboard/open-problems/pull/67) | closed by exact row | deterministic (tensor network or exact), no sampling error |  |
| square_64_O_3 | -3.1641828 | -3.164199 | [#160](https://github.com/quantum-many-body-leaderboard/open-problems/pull/160) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_100_O_3 | -3.16977 | -3.1699812 | [#161](https://github.com/quantum-many-body-leaderboard/open-problems/pull/161) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_121_O_2.8 | -2.99099 | -2.991064 | [#164](https://github.com/quantum-many-body-leaderboard/open-problems/pull/164) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_121_O_2.9 | -3.08073 | -3.0807525 | [#163](https://github.com/quantum-many-body-leaderboard/open-problems/pull/163) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| square_121_O_3 | -3.1721 | -3.1721107 | [#162](https://github.com/quantum-many-body-leaderboard/open-problems/pull/162) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |

### Impurity

| System | To beat | Best open entry | PR | Margin | Evidence | Other PRs, better research |
|---|---:|---:|---|---:|---|---|
| TB-DMFT-SOC_9 | -112.87177033737 | -112.87177033767 | [#84](https://github.com/quantum-many-body-leaderboard/open-problems/pull/84) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| TB-DMFT_9 | -112.90428524371 | -112.90428524414 | [#82](https://github.com/quantum-many-body-leaderboard/open-problems/pull/82) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |
| TB-DMFT_19 | -224.3360713048 | -224.3360713063 | [#119](https://github.com/quantum-many-body-leaderboard/open-problems/pull/119) | below, no error bar | deterministic (tensor network or exact), no sampling error |  |

### Hchain

| System | To beat | Best open entry | PR | Margin | Evidence | Other PRs, better research |
|---|---:|---:|---|---:|---|---|
| chain_22_O_R1_sto6g | no value listed | -0.3498063 ± 0.00011 | [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) | first state | two full-budget verifier runs by us, both passed |  |
| chain_22_O_R1.4_sto6g | no value listed | -0.50363478 ± 0.00012 | [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) | first state | two full-budget verifier runs by us, both passed |  |
| chain_22_O_R1.8_sto6g | no value listed | -0.52557643 ± 0.00012 | [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) | first state | two full-budget verifier runs by us, both passed |  |
| chain_22_O_R2.8_sto6g | no value listed | -0.46664713 ± 0.00014 | [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) | first state | two full-budget verifier runs by us, both passed |  |
