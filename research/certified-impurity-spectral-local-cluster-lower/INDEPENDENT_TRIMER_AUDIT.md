# Independent SB trimer extension audit — PASS

Prior source/one-body/dimer and TB independent manifest b13cb056a08a82aa3a46968378f0572547aacce1, author trimer exact checker 779d0576517f60eca1f6c89cdaa625ec7dc6cdfb. Author DATA, N, MU text exactly identical to prior audited SB source incl all independently extracted HDF. No change to TB, SOC/large excluded.

Trimer consists of actual same impurity with two selected distinct bath orbitals per spin. Local C=−μ(n_d↑+n_d↓)+β_iΣσ n_iσ+β_jΣσ n_jσ+τ_iΣσ hopping(d,i)+τ_jΣσ hopping(d,j)+U n_d↑n_d↓. Free residual retains all modes with impurity diagonal e0+μ, chosen bath diagonals eps−β_i,j and hybs V−τ_i,j. Every coefficient recombined exactly (including negative β) independently. No discarded bath or number constraint on local state. Embedding number-preserving even CAR operator into full mode Fock is unitary permutation/tensor identity; no independence assumed.

Alternate interleaved order b1_up,d_dn,b2_up,b1_dn,d_up,b2_dn, general prefix CAR signs with two nonadjacent bonds. Full 64×64 Hermitian matrix constructed independently; exact block inventory all16 species occupation pairs, sum64 and max9. All off-block entries exactly zero. For all four proposals plus four zero-extra dimer controls, exact reverse-basis and reverse-elimination positive rational pivots verify every sector lower; numerical eigvalsh only proposes endpoints. Full residual rank-certified via prior alternate determinant signs and exact upper rank as independent check; all grand/fixed sums exactly reproduce author. Both source and local split signs verified. All-zero added bath coefficients tensor an arbitrary free spectator state, independent exact recovery of prior dimer endpoint in every case.

Selected all-Fock total lower bounds, exact gains over dimer:
- Impurity/SB-IMP_9 −668363229/62500000 = −10.693811664, gain 2998983/50000000 = .05997966; fixed (5,5) optional −534690579/50000000 = −10.693811580.
- Impurity/SB-DMFT-MT-HF_9 −4683995987/200000000 = −23.419979935, gain 10954421/500000000 = .021908842.
- Impurity/SB-DMFT-MT-AHF_9 −13988783297/1000000000 = −13.988783297, gain 10015937/200000000 = .050079685.
- Impurity/SB-DMFT-MI-HF_10 −34676715119/1000000000 = −34.676715119, gain 20577257/1000000000 = .020577257; fixed (6,5) optional −34676715021/1000000000 = −34.676715021, actual source asset SB-DMFT-MI_9 contains ten bath sites.

Choose grand scope as primary since no fixed-sector assumption. Existing ED values unchanged and separate calibration, not numerical record. All four new stronger candidates and prior dimer/μ-only/positivity controls, TB robust floors and conditional SOC/119/309 excluded as before. No active registry change done yet.
Replay: combine previous independent.py from prior manifest with independent_trimer.py and SB_trimer.py. OPENBLAS_NUM_THREADS=1 python -B independent_trimer.py SB_trimer.py. All results exact. Fresh author trimer replay log also matches four results and zero-extra controls. No public edits.
