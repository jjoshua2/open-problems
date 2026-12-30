# PC-91501 AP8 exact single-residual refinement
Prospective claim: 92b9e5a3cd44120b45a737b4b703d08f1f282cf2, clean startup audit cd449dd70915a58ebe3eddbb487e85813ad62a45834c82c789644e23a8dee623. Frozen physical AP8 M10 integer q SHA256 f3fb064913fc13dc066dc8b89786b7c147dd8d2c78ed834fcdf75dd158bc4423 and previously independently certified second spectral pole β=−11.177345839943 t in full D8-invariant sector (unique ground invariant by positivity). No new pole, optimization rank or other state scan.

## Prelock
A=4H, R=(A+46)q. For every integer k in [-16384,16384], take ψ=65536q+kR. Discard if exact μ≥β. Select minimum exact Temple width V/(β−μ), ties least |k| then k. This is deterministic one-dimensional coefficient selection within the previously fixed span, not iterative fitting. Outward directed ticks at 1e-12 for final upper/lower. Gate width≤.005t; stretch≤.001t. Compare unchanged trial using same pole.

## Exact computation
Factorial coordinates q give amplitudes q/√(prod ν_i!), metric w=orbit_size*12!/prod ν_i!. The full centered signed Hamiltonian A is integer:
Aq=(4r−18)q−4 sum electronic neighbors q'−3 sum_i (2n_i−1)(ν_i q_down+q_up).
D8 orbit cover exact, AP CAR each hop negative. Apply A from M10→M11 (332232 rows) then again M11→M12 (553342 rows), **zero-pad input before each application**, so all upward exterior transitions are preserved. M12 has 221110 new rank12 rows and 3527160 expanded states. Norm and mean match prior M10 embedded in 12! metric. m2 exactly matches independently audited M11 H² moment times 12 and q·A²q=(Aq)·(Aq). m0..m4 are weighted q², q·Aq, (Aq)², Aq·A²q, (A²q)². The complete exact per-rank contributions and all three bank commitments are in moments.json. Full bank plaintext JSON files are exact ordered integer strings, not float.

For x=65536+46k,y=k:
N=x²m0+2xym1+y²m2;
4μN=x²m1+2xym2+y²m3;
16N E[H²]=x²m2+2xym3+y²m4.
Exact V=E[H²]−μ². All trial vectors remain in original D8 invariant sector. The parent pole therefore applies without change. Temple lower μ−V/(β−μ), Rayleigh upper μ. All optimization and directed rounding in Python Fraction. The frozen optimizer picks k=−704 (−11/1024) and gives physical ground interval [−11.390947910616, −11.388276707966] t. Width .002671202650 t, 73.28797% narrower; .005 pass, .001 nonwin. With independently audited separable energy [−10.691606481268,−10.691606481267], full physical-vs-separable gap [0.696670226698,0.699341429349]t, width .002671202651t. No phase or five-decimal claim.

## Reproduce
Run python replay.py, requiring Node and Python 3, from this directory; Linux CPU affinity limit 2 cores. It recreates all exact bank JSON, moments and optimization logs, and resource receipt. The previous H² exact integer is included as a constant to remove external path dependencies. Verify SHA256SUMS before replay; resources.json is execution dependent. Author pass only; independent audit required before registration.
