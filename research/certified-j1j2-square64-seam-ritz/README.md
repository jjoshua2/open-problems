# Exact finite 8x8 periodic J1–J2 seam-response Ritz spaces

Actual spin-1/2 benchmark IDs J1J2/square_64_P_0.9 and J1J2/square_64_P_1, official metadata pinned at 8f93cdc52874c5da118c520485f6ce9b5d2eda16, same raw blob on current upstream. Source copies included. J1=1; physical Hamiltonian uses S·S, QMBL raw total uses Pauli dot, hence raw total =256 times physical per-site energy. These are restricted finite-subspace variational eigenvalues, NOT full ground eigenvalues, TDL or phase results.

|J2| prior exact product upper/site | 7D restricted minimum interval | 8D restricted minimum interval | official sampled nominal |
|--|--|--|--|--|
|.9|−.5168927708072979|[−.568925732880,−.568925732879]|[−.580918518244,−.580918518243]|−.637518|
|1|−.5743253008969976|[−.630522655838,−.630522655837]|[−.644574875141,−.644574875140]|−.700508|

Improvement over prior independently verified exact product by >.0640257 and >.0702495/site. No claim of beating nominal sampled VMC; both remain weaker. Prior seed credited to research/certified-j1j2-finite-state-observables at a8cb4b79c7b3cd6ef8d2c1f67bc38d4fc20df416, independent archive SHA256 8edba5991e5aef401b5bcbadc22f465df176d42e031c957c95c877b2ca606242. Prior physical product rational bounds −4933373387/9544287840 and −4933373387/8589859056. Seed q integer local 16-spin 4×4 open tile, norm²17179718112; bit complement even, fixed 8 up and 8 down. Complete 65536 integer vector in seed.json (little endian int16, base64 zlib). SHA256 raw16 a330fdf04456964a2fd2f4bb011d08ed2f9c9813a162687e88f7d0ba58331e15; raw64 a9ded0ba8724d9889cadab729fdee3c3efc67e2a5279b46b68fcdc82b118de9e.

## Geometry and exact contractions
For parity p=0,1 and u=0..7,v=0..3, (x,y)=(p+u+v,u−v) mod8, tile index 2p+floor(u/4), local coordinate (u mod4,v). All64 distinct. Periodic 128 NN+128 NNN, 96 intratile NNN, grouped cross tile bonds 01 and23:16 NNN each; 02 and13:50 NN each; 03 and12:14 NN each. All included, no omitted outer seams. H_int has integer coefficients with J2=num/den, H_int/(4*den*64) physical per site.

Ψ=q^⊗4. Let K_ab be the exact integer intertile Hamiltonian summed over all literal bonds between a,b. 7D span {Ψ,K_eΨ : e among six unordered pairs}; 8D adds K01 K23 Ψ. Every single-tile one-spin expectation zero by fixed Mz and complement; q is real. Hence all single seam vectors orthogonal to seed and each other due unmatched response tile. Added double vector similarly orthogonal to all. Every exact Gram diagonal positive.

Primary real operator representation uses Z, X, iY with the negative iY⊗iY coefficient; local q^T word q is evaluated by XOR and parity. Alternate independent implementation uses Z,P,M ladder with ZZ+2(PM+MP), direct sparse local actions in magnetization sectors 7/8/9, independent oriented displacement geometry. Both form exact local Gram, intratile Hamiltonian and single-spin insertion matrices; int64 guards cover local absolute dot sums by Cauchy and ||H_loc||≤72, integer object arithmetic for global products.

Offdiagonal H entries are not all zero. For same seam full local insertion on both endpoints included; single↔single sharing one tile requires closing triangle seam through other two, and contraction uses W_e, W_f, W_g, exact local Gram on shared node and q spectators. Disjoint singles cannot couple through a single H bond (four unmatched tile responses). Double diagonal includes local response energies on both disjoint pair blocks; cross coupling between paired blocks vanishes as each pair state has total Mz=0 and complement even (no assumption of separately fixed tile charge). Single↔double: matching pair contracts with complementary pair norm; other pairs give four-cycle contraction using exact response overlap and complement-seam insertion on unmatched tiles. Base↔double zero since H can only touch two tiles. All cases evaluated in both independent exact operator representations and matrices agree literally.

Rational witness coefficient tuples included, explicit nonzero Rayleigh quotient. Full Gram/H all entries decimal integer strings. Lowest generalized restricted interval certified using rational LDL of S H−v (4*64*den)G at S=10^12 adjacent integer endpoints. PD lower strictly below min, first nonpositive pivot upper non-PD gives min≤upper; G strictly positive. Raw total intervals and rational trial energies computed identically.

## Replay
In directory with named files below, Python3 NumPy SciPy:
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B primary.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B alternate.py
python -B check_spectrum.py 7
python -B check_spectrum.py 8
No optimizer or floating-point spectral decision required; numerical display fields not used to certify energies. 7D is strict principal subspace of 8D. Authors replayed primary and alternate exact tables; independent reviewer still required.

## Immutable Git objects
- primary.py: 9cf1de757a8c420cac8c272a40c54f15e859964f
- alternate.py: 9bdda15cc76063031ae8443d50a7b23994781596
- seed.json: fe9702b1241a8db8638876f431b7617052f14055
- matrices7.json: 0742634519d073b2bde4b74b61412868064fb8ee
- matrices8.json: b9de565b6f328a9b58fb9f5cb1fdb00336539ce4
- spectrum7.json: feef1883bcb0cbf232391ebcb2723c1503ae8a8b
- spectrum8.json: 2c7d3f9fa4849aae21cc7a3ce1fcbe8143174c3d
- check_spectrum.py: 716440f7cf0b1c48d2028d35496cd729749d4ace
- source_0.9.json: 2d1e536f0310716cb1f7211cb4e7f2ebb901e72e
- source_1.json: 46a8155fcab0f341ff12fbd30ec072e1c12517a8
