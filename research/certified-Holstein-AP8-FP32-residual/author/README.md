# PC-91501 AP8 M18 single-residual exact Temple refinement / FP32-scale target
Prospective claim 46402ba647e8ee3eaf14922d59b0e375c01e51f3, clean startup audit bd7c7459b5497ced31f73299b6e41fc535a41e022cc74405ab46ea64752d0d5c. Sole frozen M18 trial q SHA256 124649327ba2a71555a94099a26427e63412af5049612ff57794ff487195239c; parent exact ground width 1.40359e−7t. Fixed previously independently certified D8 invariant sector second pole β=−11.10 t.

## Fixed protocol
A=4H and R=(A+46)q. In invariant two-dimensional span, take ψ_k=65536q+kR for every integer k in [−16384,16384]. Discard exactly μ≥β; choose minimum exact Temple width V/(β−μ), ties smallest |k| then k. No additional directions, variational rank scan, pole scan, adaptive coefficient grid, floating fit, full M20 matrix, or alternative candidate. Gate certified class width ≤1e−7 t.

## Exact full-domain moments
Physical AP8 N=4, t=ω=1, g=3/2. Centered oscillator factorial coefficients, complete D8 orbits and multiplicities from frozen parent's key ordering. All occupancy fields 5 bits, sufficient through rank20. A on q:
Aq=(4r−18)q−4Σ electronic neighbor q'−3Σ_i(2n_i−1)(ν_i q_down+q_up).
Compute Aq across complete M19 (9,725,112 D8 reps / 155,405,250 expanded), input zero outside M18; then apply A again on this Aq over full M20, input zero outside M19. No omitted exterior or projected power. Bank19 and bank20 JSON exact integer strings in rank/tuple/representative order. Apply integer row-sum safe bounds ≤7r+74, hence |Aq|≤207×10^12 and |A²q|≤214×207×10^12<2^56; both integer vector computations fit signed int64 before guards. Signed hopping CAR seam validated. Factorial weights use GMP integers w=orbit_size×(20!/prod ν_i!), because 16×20! exceeds uint64 even though 20! fits. Exact per-rank sums weighted q², q·Aq, (Aq)², Aq·A²q, (A²q)², q·A²q; cross identity q·A²q=(Aq)² and m0,m1,m2 match inherited M19 exact integer receipts ×20. Full per-rank receipt in moments.json.

For x=65536+46k,y=k and m0…m4 as above:
N=x²m0+2xym1+y²m2; 4μN=x²m1+2xym2+y²m3; 16N E[H²]=x²m2+2xym3+y²m4. All arithmetic Fraction exact; V=E[H²]−μ². Same invariant sector, so inherited pole valid. Temple lower μ−V/(β−μ), Rayleigh upper μ; directed ticks 10^-12 for physical and separable-class gap. Sole result from fixed grid.

## Replay
Linux g++ with GMP/OpenMP, Python 3. Compile g++ -O3 -fopenmp -std=c++17 -o moments moments.cpp -lgmpxx -lgmp. Run python launch.py, which checks parent q18 and moments receipt via SOURCES.sha256; AP8_PARENT_DIR defaults /tmp/ap8_m18. Two CPUs, max 30 mins, 4GiB, exact all moments and optimizer. Full bank files are reproducible, frozen complete ordered arrays. No external submission, author evidence pending independent peer.

## Result
Grid selected k=−504, dyadic coefficient −63/8192. Exact normalized μ=−11.38839732346137258929821776396821298170t, variance 8.862219145087161930167390137411683695954e−9 t². E0 interval [−11.388397354191,−11.388397323461]t, width 3.0730e−8t. Exact class gap using inherited separable class energy interval [−10.691606481268,−10.691606481267]t is [0.696790842193,0.696790872924]t, width 3.0731e−8t. FP32-scale width≤1e−7 PASS, 78.1% reduction relative parent; both ground endpoints round to same binary32 value −11.388397216796875, but class gap endpoints cross a binary32 midpoint (do not claim uniquely rounded FP32 class-gap). No new pole, phase claim, or external submission.

Full M20: 13,613,355 orbit rows /217,567,350 expanded states; included complete rank20 exterior 3,888,243 orbits /62,162,100 expanded, positive m4 contribution. Cross identity and prior moments all exact. Original wall 48.002815s, peak RSS 1,048,252 KiB, CPU affinity 0/1. Author only; independent replay required.
