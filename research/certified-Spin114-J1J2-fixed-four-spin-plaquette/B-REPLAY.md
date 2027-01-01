# Spin114 fixed four-spin plaquette transfer — Lane B independent frozen replay

Actual claim 4a7bb1f6318dad73ade9351e528b9eb1ffc55794 Git blob d8e89465bae6b6a78961a8d282f4c3956465e24e. Exact postclaim audit /tmp/spin114-plaquette-postclaim-audit.json SHA d59c390c1804af2043503c601f397ae9ea1d7b58f0afc53b2756d2ea34d86d5f, rehashed read-only, current overlap scope Heisenberg-only separate claim and 48 fixed nontriangular J1J2 rows. Root supplied current head1a14789a6a699241f84957367ecb408f0323f290 with unchanged ledger/claim; active explicit upper Git da09885947c75518d8124a6e37bfceb958b863ca. Independently inspected exact live X-bipartite-cover-dimer-transfer claim Git ae7abed5b1c6be4995515b0c907391fa51e958d3: Heisenberg-only, no intersection. No external write, no eigensolver and no Lane A data access.

Frozen source note Spin114-J1J2-fixed-plaquette-LaneB-independent-checker-2027-01-01.py SHA d13475ce0c97047b647ce798a4baf227d5829527946e570284767786c4764e30; exact source-input JSON note Spin114-J1J2-fixed-plaquette-LaneB-independent-source-inputs-2027-01-01.json SHA1c3c316e1a6905e7e104ef01032bc63b27ecfa0c565043aa9dc273ac7beff3d4 includes exact pinned ROWS.csv text and matched current ledger lines plus all 48 official connector blob pin receipts. Native raw PRECOMPARE note Spin114-J1J2-fixed-plaquette-LaneB-independent-PRECOMPARE-2027-01-01.json SHA3125b66b760cf401dffdc1c7a19df11b75c828b62c9d401834b412c8bd9ab5d5; canonical rows SHA0e6ac336333af9173505997a4e814dcbbf9e02a31c7bfbb945637e425548608e. These are exact read-only outputs; no reruns before independent comparison.

Reproduction (only for separately authorized reviewer): materialize exact two notes as checker.py and inputs.json, use working directory containing original frozen Spin114-600-pinclosure-actual-20270101/B and Spin118-native-ingress-20270101/B directories, then timeout 300s taskset -c 6 python -I -B checker.py "$(cat inputs.json)". Actual run used identical checker source through python -I -B -c with input JSON argument; exit0, single CPU6, CPU 0.925374535s, wall 1.099621789s, peak RSS 56092KiB. No file modification/retrial. Verified original exact B TARGET-FINAL fa4e2e3... and prior B TARGET-FINAL7faed3... all 252+157 member hashes, old source graph cbc47939..., target raw 3315d233..., exact archived official main/pin bytes plus separate GitHub connector 48/48 source blobs at immutable official05ae8fd7ab5a4e4baf336d4f658590397ecec1fc; independent P40 convention authenticated via archived PR20.patch c3759e20... (literal6,2;-2,6 and reflection).

Local six-amplitude wavefunction norm squared12. All twelve X/Y/Z one-site expectations zero (integer real/imag numerators exactly zero). In site order (0,0),(1,0),(0,1),(1,1), the exact NN Pauli-dot contraction -2, NNN +1, as derived by explicit X/Y/Z bit actions and independently checked with 2*swap-I. Each original typed weighted bond re-enumerated by exact quotient equivalence and BFS, checked against both prior graph proof and prior physical graph keys and hashes. Tile anchors generated independently in index-four even sublattice quotient; all 4-site tiles complete and disjoint, actual tilted P40 covered. Every original NN/NNN physical edge exactly once, cross-tile terms vanish by product-state one-site means; raw Pauli total and physical S·S per site =raw/(4N). Per-row full tilings, source and contribution hashes frozen in PRECOMPARE; no state candidate variation. Strongest compatible exact upper in current ledger and archived exact Spin114 row agree on each of fixed48. All misses preserved. Summary 38 strict, 2 ties, 8 misses. This is a Lane B receipt only until root's blind independent postcompare and registry approval.

| instance | exact proposed S·S/site | raw Pauli total | prior S·S/site | exact gain | gate |
|---|---:|---:|---:|---:|---|
| J1J2/rectangular-4x6_24_P_0.5 | -7/16 | -42 | -3/8 | 1/16 | strict |
| J1J2/square_16_P_0.05 | -79/160 | -158/5 | -19/40 | 3/160 | strict |
| J1J2/square_16_P_0.1 | -39/80 | -156/5 | -9/20 | 3/80 | strict |
| J1J2/square_16_P_0.15 | -77/160 | -154/5 | -17/40 | 9/160 | strict |
| J1J2/square_16_P_0.2 | -19/40 | -152/5 | -2/5 | 3/40 | strict |
| J1J2/square_16_P_0.3 | -37/80 | -148/5 | -3/8 | 7/80 | strict |
| J1J2/square_16_P_0.35 | -73/160 | -146/5 | -3/8 | 13/160 | strict |
| J1J2/square_16_P_0.4 | -9/20 | -144/5 | -3/8 | 3/40 | strict |
| J1J2/square_16_P_0.45 | -71/160 | -142/5 | -3/8 | 11/160 | strict |
| J1J2/square_16_P_0.48 | -11/25 | -704/25 | -3/8 | 13/200 | strict |
| J1J2/square_16_P_0.52 | -87/200 | -696/25 | -3/8 | 3/50 | strict |
| J1J2/square_16_P_0.6 | -17/40 | -136/5 | -3/8 | 1/20 | strict |
| J1J2/square_16_P_0.7 | -33/80 | -132/5 | -3/8 | 3/80 | strict |
| J1J2/square_16_P_0.75 | -13/32 | -26 | -3/8 | 1/32 | strict |
| J1J2/square_16_P_0.85 | -63/160 | -126/5 | -17/40 | -1/32 | miss |
| J1J2/square_16_P_0.9 | -31/80 | -124/5 | -9/20 | -1/16 | miss |
| J1J2/square_16_P_0.95 | -61/160 | -122/5 | -19/40 | -3/32 | miss |
| J1J2/square_16_P_1.0 | -3/8 | -24 | -1/2 | -1/8 | miss |
| J1J2/square_36_P_0.1 | -39/80 | -351/5 | -9/20 | 3/80 | strict |
| J1J2/square_36_P_0.2 | -19/40 | -342/5 | -2/5 | 3/40 | strict |
| J1J2/square_36_P_0.3 | -37/80 | -333/5 | -3/8 | 7/80 | strict |
| J1J2/square_36_P_0.35 | -73/160 | -657/10 | -3/8 | 13/160 | strict |
| J1J2/square_36_P_0.4 | -9/20 | -324/5 | -3/8 | 3/40 | strict |
| J1J2/square_36_P_0.45 | -71/160 | -639/10 | -3/8 | 11/160 | strict |
| J1J2/square_36_P_0.48 | -11/25 | -1584/25 | -3/8 | 13/200 | strict |
| J1J2/square_36_P_0.5 | -7/16 | -63 | -3/8 | 1/16 | strict |
| J1J2/square_36_P_0.52 | -87/200 | -1566/25 | -3/8 | 3/50 | strict |
| J1J2/square_36_P_0.55 | -69/160 | -621/10 | -3/8 | 9/160 | strict |
| J1J2/square_36_P_0.6 | -17/40 | -306/5 | -3/8 | 1/20 | strict |
| J1J2/square_36_P_0.65 | -67/160 | -603/10 | -3/8 | 7/160 | strict |
| J1J2/square_36_P_0.7 | -33/80 | -297/5 | -3/8 | 3/80 | strict |
| J1J2/square_36_P_0.8 | -2/5 | -288/5 | -2/5 | 0 | tie |
| J1J2/square_36_P_0.9 | -31/80 | -279/5 | -9/20 | -1/16 | miss |
| J1J2/square_36_P_1 | -3/8 | -54 | -1/2 | -1/8 | miss |
| J1J2/square_36_P_1.2 | -7/20 | -252/5 | -3/5 | -1/4 | miss |
| J1J2/square_36_P_1.5 | -5/16 | -45 | -3/4 | -7/16 | miss |
| J1J2/square_40_P_0.1 | -39/80 | -78 | -9/20 | 3/80 | strict |
| J1J2/square_40_P_0.2 | -19/40 | -76 | -2/5 | 3/40 | strict |
| J1J2/square_40_P_0.3 | -37/80 | -74 | -3/8 | 7/80 | strict |
| J1J2/square_40_P_0.4 | -9/20 | -72 | -3/8 | 3/40 | strict |
| J1J2/square_40_P_0.5 | -7/16 | -70 | -3/8 | 1/16 | strict |
| J1J2/square_40_P_0.55 | -69/160 | -69 | -3/8 | 9/160 | strict |
| J1J2/square_40_P_0.6 | -17/40 | -68 | -3/8 | 1/20 | strict |
| J1J2/square_40_P_0.65 | -67/160 | -67 | -3/8 | 7/160 | strict |
| J1J2/square_40_P_0.7 | -33/80 | -66 | -3/8 | 3/80 | strict |
| J1J2/square_40_P_0.8 | -2/5 | -64 | -3/8 | 1/40 | strict |
| J1J2/square_40_P_0.9 | -31/80 | -62 | -3/8 | 1/80 | strict |
| J1J2/square_40_P_1 | -3/8 | -60 | -3/8 | 0 | tie |
