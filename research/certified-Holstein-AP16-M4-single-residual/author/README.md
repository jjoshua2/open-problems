# Actual AP16 Holstein single-residual exact Rayleigh refinement
Prospective claim 85b610072dda2f51c1ca409d3a455de08d7b1430, actual postclaim clean audit 72445b4f22b056099cacafab3afd629bec6e4dc2bdb73b9e73c613142fe74028. Sole frozen centered M4 q SHA256 77a4de0d4d6dbf9cfc107b920e661870df0a6b8de1fec9215f2fe97be8f48660, parent exact U−22.320289007334t and V≈1.19107891348t². Holstein/chain_16_A_f8_w1_g1.5, fixed8 spinless, t=ω=1, g=1.5, signed antiperiodic. Inherited true lower unchanged; no spectral pole certified for present trial.

## Fixed selection
A=4H, R=(A+90)q. ψ_k=65536q+kR, every integer k in inclusive [-16384,16384]. Minimize exact Rayleigh μ only, ties smaller |k| then signed k. Variance evaluated after same choice; no optimization of variance, alternative trial, rank/parameter scan or additional direction. Gates strict U gain≥.01t and variance reduction≥25%, report separately.

## Preflight and exact full-domain moments
Original 3-bit occupancy fields (max rank6 fits; 48 lower bits, 16 upper electron mask), all 12,870 fixed8 masks, 32 D16 simultaneous site permutations, signed CAR AP seam. Preflight exact count M4 1,950,974 D16 rows, M5 8,188,064, M6 30,018,404 and 960,269,310 physical expansions; rank6 alone 21,830,340 orbits /698,377,680 expanded. Conservative memory bound 2,715,808,016 bytes <3.5GiB; only M4/M5 lookup allocated, M6 fully streamed, no large sparse matrix.

Centered factorial coordinate A:
Aq=(4r−36)q−4Σ electronic hopping q'−3Σ_i(2n_i−1)(ν_i q_down+q_up).
Compute Aq over every M5 orbit from q padded beyond M4; then A²q over every M6 orbit from Aq padded beyond M5. Full exact integer arrays preserved. Integer row sum ≤7r+148 ≤190, hence |Aq|≤183·10^12 and |A²q|≤190·183·10^12<2^55; no signed intermediate overflow. Exact GMP metric w=orbit_size*6!/prod ν_i!, complete per-rank m0…m4 = weighted q², q Aq, (Aq)², Aq A²q, (A²q)² and cross q A²q. Cross identity q A²q=(Aq)² and inherited m0,m1,m2 ×6 checked exactly. Full exterior rank6 m4 strictly positive; no projected powers. Complete moment receipts, orbit counts and bank commitments.

For x=65536+90k,y=k, N=x²m0+2xym1+y²m2; 4μN=x²m1+2xym2+y²m3; 16N E[H²]=x²m2+2xym3+y²m4. Exact μ and V via Fraction; ceil μ at 1e−12 for strict physical upper. No lower from variance alone. Gate checks exact arithmetic.

## Replay
Linux g++ with GMP/OpenMP, Python3. Compile g++ -O3 -fopenmp -std=c++17 -o moments moments.cpp -lgmpxx -lgmp. Run ./moments preflight, python launch.py (AP16_PARENT_DIR defaults /tmp/ap16_center_m4, validates immutable q and moment source hashes) then receipts. Two CPUs, ≤30min, ≤3.5GiB. No public edits or submission; independent audit required.

## Result
Exact grid selected k=−1179, coefficient −1179/65536. μ=−22.40710574565457377118905798412046085046t, certified U−22.407105745654t; strict U gain .086816738320t vs sole M4 parent (.01 gate PASS); combined U gain .103247316011t vs previous pre-M4 strongest. Exact V=.6192619317471329112102814522042646154302t², reduction 48.00832046156% (25% gate PASS). No new lower from variance or phase claim. Published stochastic estimate remains better. The complete M6 exterior score covers nearly one billion expanded configurations through orbit reduction; no full M5/M6 sparse matrix. Exact Aq bank SHA ff9d37cf5060a052de6b02067ca17be18abf9bd6e3bb3dd2ad47fb84aa8e59bb; exact A²q bank SHA 5f174e1fe6c7a4778862f40d061f5957909adf244b35e81676ba73276e9ab892. Wall 54.2997s, peak RSS 649080KiB, CPU affinity 0/1. Author only pending independently audited.
