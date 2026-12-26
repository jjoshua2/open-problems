# Filtered two-tile response extension, finite J1J2 square64 P

Extension of exact 8D certificate README 03705ca8a0f2a17cde024a3397b1d8fe0ba3f631 (unchanged). Same source, same exact local q, literal periodic geometry, same 256 Pauli raw total per physical/site normalization. Required old files seed.json fe9702b1241a8db8638876f431b7617052f14055 and matrices8.json b9de565b6f328a9b58fb9f5cb1fdb00336539ce4. Official sources .9 2d1e536f0310716cb1f7211cb4e7f2ebb901e72e and 1 46a8155fcab0f341ff12fbd30ec072e1c12517a8 at same upstream pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16.

## Result
|J2| certified 8D minimum interval/site | certified 13D minimum interval/site | improvement > | nominal sampled comparator |
|.9|[−.580918518244,−.580918518243]|[−.582281563608,−.582281563607]|.001363045363|−.637518|
|1|[−.644574875141,−.644574875140]|[−.646159663110,−.646159663109]|.001584787968|−.700508|

Gain per five added dimensions >.0002726/.0003169, versus original diagonal double (one added dimension) >.01199/.01405. Closes ~2.4%/2.8% of remaining gaps to sampled nominal, no nominal record, no full Hilbert ground claim. 13D exact G positive definite and energy endpoint bracket via exact rational LDL. All actual H terms included, not relying on independent block approximation for cross entries.

## Predictor and nonwins
All three disjoint matchings alone gave 10D screen .9 −.581162958123 and 1 −.644741099294, <.000245/<.000167 gains; not certified. Separate strongest matching (02)(13) <.000192/<.000130. Chosen filtered direction: diagonal-sublattice pair 01 variable response matrix in fixed span of O_i q⊗O_j q, including q⊗q. Numerically diagonalize local Gram, drop negligible eigenvalues only for proposal, solve matrix-free lowest pair Ritz eigenvector, ratio of its response block to seed. Pair standalone product prediction −.57884259/−.64315844 (weaker than existing 8D). Therefore do not replace old state: add five vectors allowing filtered single and partial/double responses. The numeric screening ran on CPU only without enlarging local 65536-component state basis; 47 retained Gram directions, matrix-free 2210-dimensional proposal. No claim globally optimized. Projection/round and independent exact certificate supersede all proposal arithmetic.

## State and exact check
Define X,Yr=iY,Z labels as original q actions. Integer W' derived from frozen 48×48 filter proposal C0 by XX=C0XX−C0YrYr, YrYr=−XX, ZZ=2C0ZZ, all other blocks zero. This imposes exact total Mz preservation and complement evenness; scale 2^23 irrelevant to basis. In ladder representation W'_{PM}=W'_{MP}=2 XX, ZZ unchanged. W' is *shared* across both physical diagonal seam pairs 01 and23; it does not alter H. Old states 0..7 remain exactly same. Added vectors are W'01 Ψ, W'23 Ψ, W'01 K23 Ψ, K01 W'23 Ψ, W'01 W'23 Ψ. Here response operators are explicit sums of products of local Pauli actions; no cutoff, orthogonality assumption or replacement H. Arbitrary linear combinations natural finite basis; all overlaps including nonzero filtered-original terms retained.

Each basis state is product of disjoint two-tile matching factors and singleton q labels. Bra and ket each have 4 tile indices; local overlap G connects each bra vertex to ket vertex, edges of bra/ket matchings carry W matrices. For local H insertion replace one overlap by exact local H; for cross-seam H insertion replace two overlaps with corresponding one-spin local matrices. The coefficient/sign for each term is actual integer H. Every resulting factor graph has degree at most2 (matching edges plus local overlap), hence disjoint paths/cycles. Singleton index dimension1; path matrix product scalar, cycle matrix product trace. The generic connector includes all 160 raw cross bonds and 96 internal. No ignored outer coupling or orthogonality of new modes. Exact FLINT fmpz matrix path products, full 13×13 G/H integer strings; alternate uses independently computed ladder local operators and reverse-directed path order. Both matched all new 13D integer matrix entries for both couplings, including direct legacy cross controls. Primary retained original principal8 via exact prior dependency and checks seven representative old entries by generic path contraction; independent 8D replay separately. Rational LDL at adjacent 10^-12 endpoints proves min bracket; first nonpositive pivot for upper; explicit rational Rayleigh choice also evaluated.

## Replay
Place old dependencies seed.json and matrices8.json and new files in same directory. Python3 NumPy, SciPy, python-flint.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B primary13.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B alternate13.py
python -B check13.py
Use normal assertions (not -O). Screen scripts optional, numeric only, embedded old source/seed. Integer certificate no spectral floating-point decision, no optimizer. Independent reviewer pending.

## Immutable Git objects
- primary13.py: eab38066655fcbf735f51a9f2496bf9c104eb298
- alternate13.py: cfde3ab07f745f2be03b6788d1c47c14ade018da
- filter.json: b2f4ac426f0f6627ff9af110a6ff56df2ab3b502
- matrices13.json: 525cc464063ca126cbab4740feb4b9550fe0d764
- spectrum13.json: 1cd290a570e654141bc05ed34e2137a2cb653a96
- check13.py: 80fa059287656352144af6923e72ce2aa3e9f0ff
- screen10.py: d98409f0b2950c687196ce23e24675cf9e75aeca
- screen_pair.py: 41136da0d39d4b35867ee9c61ac0fd89f6bf190e
- screen13.py: 3dc012a3ca3ecf827277846f5418173959117ba9
