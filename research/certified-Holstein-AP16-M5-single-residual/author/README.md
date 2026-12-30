# AP16 Holstein M5 single-residual exact Rayleigh refinement
Prospective claim 695bfd1b39db4a4e5c52d8233fe3f46c42916da5, actual clean postclaim audit 33ad49336d409a22bc0d79bd6a275a7e18c2efddaa3cb14151c72ff886254fa4. Same actual Holstein/chain_16_A_f8_w1_g1.5, signed AP, fixed8 spinless, t=ω=1,g=3/2. Sole independently verified centered M5 q SHA256 937c10930b4e79286c44720f9008784ef7e784b6a6577b59076a8b74f60bc3c5, prior U−22.463283144785t and V=.8161409388057147953289968105319194604019t². Previous best variance V=.6192619317471329112102814522042646154302t². No current rigorous applicable second pole.

## Fixed selection
A=4H, R=(A+90)q5. ψ_k=65536q+kR, inclusive k from −16384 to 16384, select minimum exact Rayleigh μ only, ties smaller |k| then signed k. No adaptation or alternative direction, rank or coefficient scan beyond this one fixed grid. Gates strict U gain≥.02t, full variance decrease≥25% vs M5 and beat previous best variance; report separately.

## Preflight and compact exact representation
Same 3-bit occupancy fields through rank7 (max7 fits), 48-bit phonon key plus 16-bit mask, all 12,870 masks and 32 D16 permutations. Exact preflight M5 8,188,064 rows, M6 30,018,404 rows, M7 98,614,844 rows /3,155,170,590 expanded physical configurations. Rank7 alone 68,596,440 orbits /2,194,901,280 physical configurations. No M6/M7 matrix, compact exact index maps for M5/M6 only, with 64-bit keys and 32-bit indices split arrays; 2^24 and 2^26 slots respectively, linear probing and exact full key comparison (no collision alias). Sentinel UINT64_MAX impossible for a physical encoded key. Row storage released after needed generation. Conservative resident bound 2,192,023,648B <3.5GiB; necessary Aq6 bank upper disk 660,404,890B, free ~3.4GiB before run. A²q7 streamed into exact per-rank moments and canonical JSON SHA256 commitment, no full A² bank7 file; reproducible exhaustively with replay.

## Exact moment proof
Centered half-displacement factorial coordinate A:
Aq=(4r−36)q−4Σ electron hopping q'−3Σ_i(2n_i−1)(ν_i q_down+q_up).
Signed CAR AP seam tested. Compute Aq through full M6 with q beyond M5 zero; compute A²q through full M7 with Aq beyond M6 zero. No projected powers. Row sum bound ≤7r+148≤197, hence |Aq|≤190·10^12 and |A²q|≤197·190·10^12<2^56, signed int64 safe; guard every coefficient. GMP metric w=orbit_size*7!/prod ν_i!, exact m0..m4 weighted q²,q Aq,(Aq)²,Aq A²q,(A²q)² and cross q A²q. q A²q=(Aq)² and inherited m0,m1,m2 ×7 checked exactly. Rank7 exterior m4 positive. Full per-rank moment receipts and exact census match preflight.

For x=65536+90k,y=k:
N=x²m0+2xym1+y²m2; 4μN=x²m1+2xym2+y²m3; 16N E[H²]=x²m2+2xym3+y²m4. V=E[H²]−μ², Fraction exact. Directed upper ceil at 1e−12. Variance checked on same energy-optimized candidate, not used for selection. No lower without applicable pole, no ground phase inference or official record claim.

## Replay
Linux g++ GMP/OpenMP/OpenSSL dev libraries, Python3. Compile g++ -O3 -fopenmp -std=c++17 -o moments moments.cpp -lgmpxx -lgmp -lcrypto. Run ./moments preflight, then python launch.py (checks immutable source q5/moments and best prior residual optimization via manifests; AP16_PARENT_DIR, AP16_PRIOR_RESIDUAL allow archived source locations). OpenSSL SHA streaming counts every canonical JSON byte of A²q bank even without storing it. Resource cap 2CPU/30m/3.5GiB. No public ref edits/submission; author evidence pending independent audit.

## Result
Exact grid selected k=−1086, coefficient −543/32768. μ=−22.51753474168537846323332699187110606900t; certified U−22.517534741685t, strict gain≥.054251596900t vs M5 (.02 gate PASS) and total .213676312042t vs pre-M4 strongest. Exact V=.4109645095113553075774509205776694668440t², decrease49.64539946829% vs M5 and below previous best residual .619261931747133t² (both gates PASS). Full M7 rank census and exact parent m0…m2×7 and q·A²q identity pass. Necessary Aq6 canonical JSON SHA 291f1415097a5684eb98cd24c10d54d3a11340ec5a6d7330a25303d6617db809; full streamed A²q7 canonical JSON SHA e739c16a9bc09747436c31473cad8e02ed3169af824a32b416c20ae4e4dbbd3a (not stored). Wall139.728s, peak1,759,744KiB, CPU affinity0/1. No new lower/pole; published stochastic estimate remains stronger. Independent audit required.
