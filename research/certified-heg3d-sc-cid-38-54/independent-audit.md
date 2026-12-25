Independent full audit SC HEG CID upper refinement PASS. Immutable archive SHA256 242c02d6af0295961b48da9b2e7959657f40bfc38f9f64a107d85907b7be5644, ordered parts 1174864fdfa8bccbb50dc423b95409371da398af,9b5b54fcd38dc9e0d870d7613fd4a9ef6ea466fa,f7b0f7a196d933afdf3b5a26ca522f5d07b4147e,2412925d269678bceabf4775e7bfd59309183b23. SHA and manifest checked. All 4 exact official current and pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 source readbacks matched (8 reads) 2998042bf0d1cce8223d9e35b1b2ffbca6e2981d. SC periodic neutral Ewald continuum gamma, N38 19+19, N54 27+27, rs 1/2,1; official stored total Ha, divide N for per electron. 
Mathematical audit: plane wave φ_n=L^-3/2 exp(2π i n·x/L), K=-∇²/2 gives 2π² n²/L²; L³=4πN rs³/3. Orthogonal determinants indexed by distinct sorted spin orbitals; arbitrary exact integer coefficient vector defines normalized state after dividing by sqrt(Z>0); fixed N/spin populations and total momentum 0 for each determinant, no claim fixed total S. Omitted determinants exact coefficient zero, omitted basis outside projected space no error in variational expectation. Two body periodic Coulomb Fourier coefficient 4π/(L³(2π n/L)²)=1/(π L |n|²), zero-mode excluded (uniform neutral background). Diagonal direct q=0 cancels; same-spin exchange negative over unordered pairs, different spin exchange zero. Offdiagonal double substitutions Slater-Condon direct-exchange with CAR sign a†_r a†_s a_j a_i. No single substitutions in fixed total momentum and spin count because source/destination must have same spin and momentum; no >2 substitutions under two-body. Real coefficients contribution factor2 for pair conjugate. Self-image/background one-particle additive ξ/2L with ξ=-3+Σ (erfc(√π|n|)/|n| + exp(-π|n|²)/(π|n|²)) in unit cubic cell at α=√π; −2 from self and −1 from background, per-particle units correct.
Independent actual Python arbitrary-width full pair bitsets and direct CAR parity, independently generated sorted radius14 basis 251 spatial orbitals, N38/N54 exact 12001 distinct determinants each all fixed populations, zero momentum, HF reference closed shell, all others exactly 2p2h. Direct arbitrary Python integer norm/T/V contraction byte-identical to both C++ primary and GMP alternate for all four final states. No float optimizer or rounded arithmetic acceptance. Strict one CPU 2 GiB 590 s per N. Source fc3ed5c633b2b4b1d45f90877a73adf3724a1a14. Output:
INDEPENDENT PYTHON CAR exact PASS 38 05 norm 10000000000056580652540 Tsum 603490288926875870950214 V terms 29 nonzero pairs 394107 sha 9da407cf59260fcd0e10ddbf5129ea9ea5a1e71c46a25042586dbabd75d88398
INDEPENDENT PYTHON CAR exact PASS 38 1 norm 9999999999983188259825 Tsum 607637135433451510844820 V terms 29 nonzero pairs 394107 sha 28268516b0a0d38ee240b853065245510923cb3d92edf2f588bc1b6f2e79f40e

real	0m20.556s
user	0m20.430s
sys	0m0.108s
INDEPENDENT PYTHON CAR exact PASS 54 05 norm 10000000000066939905682 Tsum 1084781374678475302395922 V terms 29 nonzero pairs 407857 sha d9e8475fcc59505028506a47bd4ac2082008f338526b31ef29bbf1d592f775e5
INDEPENDENT PYTHON CAR exact PASS 54 1 norm 9999999999907007594707 Tsum 1090048215850206510050764 V terms 29 nonzero pairs 407857 sha 0ecbdc79cac0b5dfabc4bafaf87f41acf3693526c9b4a5dc60337f0adcd236d3

real	0m22.089s
user	0m21.914s
sys	0m0.057s

Independent alternate Ewald exact directed rational scale10^75, direct alternating 400 terms exp and integrated erf, Machin π, cube/sqrt integer brackets, positive ideal shifted sum tail via cube union, gives ξ≈−2.8372974794806196 with width 6.668329597912472e−22. Source 4115f5b42adbdce9803d3f6114679f800f2f692b. HF independently reconstructed ordered spatial exchange sums and minimum shell counts; exact HF source contraction equality. All four trial and HF interval outward bounds independently enclosed, strict variational improvements relative to HF lower ≥0.0357965703,0.0270543088,0.0269543671,0.0203481611 Ha/e for N38 rs.5/1, N54 rs.5/1 respectively. New upper 3.2197755253,.5395675368,3.2383750918,.5488965683. All four remain above best listed VMC central, no MC record/statistical superiority, no exact ground interval from trial interval alone. 
Prior C10 6001 determinant source direct comparison verified all four via independent CAR 5583bb2f024101e4eb3515c4c9f35728eb5a326a and independent Ewald intervals 10f86f3c1bdf3d44c1017eebd9f2540383933d2a:
INDEPENDENT PYTHON CAR exact PASS 38 05 norm 9999999999984453336014 Tsum 603120040545878114432666 V terms 24 nonzero pairs 144825 sha f7a42b5de8697073ea78cc823a0bf0e10b6a9fd7d20ac4b2afe27cf47b036d8c
INDEPENDENT PYTHON CAR exact PASS 38 1 norm 9999999999928218536697 Tsum 606738407032129217881914 V terms 24 nonzero pairs 144825 sha d6c3b679f5138d6ddf9d2429fbc70d28287c965634d60f2003182b1621c36188

real	0m5.132s
user	0m5.070s
sys	0m0.059s
INDEPENDENT PYTHON CAR exact PASS 54 05 norm 10000000000014653484182 Tsum 1084017733077450281612018 V terms 23 nonzero pairs 158040 sha ff239fa375fb302280bcf50d5dd496d7f0eb5eacc162423be394bd0a4417008f
INDEPENDENT PYTHON CAR exact PASS 54 1 norm 10000000000075043648469 Tsum 1088589876977545471963602 V terms 23 nonzero pairs 158040 sha e422fed76441da5517aff3f08ea2d494d7413d1ec417b58266b707936bf24169

real	0m6.088s
user	0m6.019s
sys	0m0.021s

independent Ewald xi interval -2.8372974794806196 -2.8372974794806196 width 6.668329597912472e-22
independent C10 prior comparison PASS 38 1 strict gain ≥ 13590559/5000000000
independent C10 prior comparison PASS 38 1/2 strict gain ≥ 16937223/5000000000
independent C10 prior comparison PASS 54 1 strict gain ≥ 4150647/1250000000
independent C10 prior comparison PASS 54 1/2 strict gain ≥ 45461279/10000000000

Certified lower/upper actual comparison snapshot registry fcb5c763f0340560aa1efe303bce43eb4db411e6, proof key HEG3D-SIGNED-Q0-LARGE (not a new lower). 
HEG3D/sc_38_P_19_19_0.5 L 761929/250000 U 32197755253/10000000000 new gap 1720595253/10000000000 HF gap lower 519640239/2500000000 improvement lower 357965703/10000000000 proof https://github.com/jjoshua2/open-problems/blob/fcb5c763f0340560aa1efe303bce43eb4db411e6/CERTIFIED_LOWER_BOUNDS.md#L5687
HEG3D/sc_38_P_19_19_1 L 227367/500000 U 674459421/1250000000 new gap 106041921/1250000000 HF gap lower 139859807/1250000000 improvement lower 16908943/625000000 proof https://github.com/jjoshua2/open-problems/blob/fcb5c763f0340560aa1efe303bce43eb4db411e6/CERTIFIED_LOWER_BOUNDS.md#L5688
HEG3D/sc_54_P_27_27_0.5 L 3059621/1000000 U 16191875459/5000000000 new gap 893770459/5000000000 HF gap lower 2057084589/10000000000 improvement lower 269543671/10000000000 proof https://github.com/jjoshua2/open-problems/blob/fcb5c763f0340560aa1efe303bce43eb4db411e6/CERTIFIED_LOWER_BOUNDS.md#L5689
HEG3D/sc_54_P_27_27_1 L 229691/500000 U 5488965683/10000000000 new gap 895145683/10000000000 HF gap lower 549313647/5000000000 improvement lower 203481611/10000000000 proof https://github.com/jjoshua2/open-problems/blob/fcb5c763f0340560aa1efe303bce43eb4db411e6/CERTIFIED_LOWER_BOUNDS.md#L5690

Spin/charge transfer independently reproduced by exact spin-orbital shell geometry, lower K0 and direct e slack B=rs²U+.9rs−K0lower. All 4 finite source rows and all 36 charge caps accepted via tighter rational arithmetic; 19 strict improved. Max total S in fixed-N spin-unrestricted theorem using highest-weight SU2 representative: N38 rs1 S≤13 from14, rs.5≤9 unchanged; N54 rs1 ≤17 from18, rs.5≤11 unchanged. New exact variational upper comes from spin-balanced state, hence valid unrestricted upper; all sectors cover actual balanced even-N ground via SU2. Ground or near-ground energy threshold with strict gap excludes above max S; no ferromagnetism or actual total spin inference. Shift rank computed from exact set differences, gap from min out-of-shell energy, Q-Q high endpoint, charge Fourier cap positive smearing, 1/N adjoint correction retained, intensity ≤S(q)/N. Prior audited HEG charge/Bragg receipt 7973c32997235f38162db9be1bba7a2bfb53fb3a. No fixed-r Wigner/phase conclusion. All comparisons physical Ha/e, not stored total. No public edits.