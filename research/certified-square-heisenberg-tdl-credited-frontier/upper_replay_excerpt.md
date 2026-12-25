# Square Heisenberg TDL recovery record after workspace reset (Dec 25 2026)

Target actual QMBL Heisenberg/square_inf, tdl/Heisenberg/square_inf.json blob d31841b820161cac9451f19746c48d0dd1d27df3 at upstream pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16; current main was identical. Spin 1/2 nearest-neighbor antiferromagnetic square J=1, no sector. QMBL raw energy/site = 4*S.S/site.

Credited user Claude Opus 5.6 #360578 https://github.com/lefttosolve2/open-math-agents/pull/360578, fork jjoshua2/open-math-agents head 906f429b23487b8564fe72928d05b01c01b4117c path evidence/physics/square-lattice-heisenberg-ground-state-energy/jjoshua2-1/run.py, blob d35d9b5c130f1721ed6f5d7835bf5fa7fe03931d. README blob 89bdcde982bf267439b00eb7c89271bf0160d0ae, claim.json 94c2adbd9ad12b301a77fed1ff1606522676d4e2. All three raw fetched source blobs verified locally against Git hash. Rerun by retrieving those files to external/360578/ and writing provenance.json with files containing paths and sha. New strict-trig wrapper restored as durable Git blob 36bf228c5d6a53b157b04d8ddd5462367dfd6194 in jjoshua2/open-problems (unattached to public branch). It replaces mpmath sin/cos accuracy hypothesis with rational Taylor/Lagrange enclosure, correctly rounds phases as binary64. Source state and physical parameters unchanged. Full replay completed before reset; exact final lines observed (excerpt, not raw original log):

[ 313.7 s] seam b: energy -3.333803664, error 5.7e-06, 214348 matrices
[ 313.7 s] energy per site -0.668483483, error at most 7.2e-07
{"interval": ["-0.75", "-0.66848"]}
TRIG CERT 538 586597454344709/9007199254740992 1.0189671945836686e-16

Independent geometry audit proved exact 2 bonds/site; tested 24x24,48x36,144x144 seam/inside coverage and layer disjointness, D4/bipartition on square. Six independent D=1 product-state physical X/Y-axis tracing checks for both seams matched source density matrix (max 1.4433e-15). No second independent full MPS contraction. Remaining source IEEE norm/error analysis unchanged. Credited upper -0.66848 S.S/site, raw -2.67392. This is completed local proof replay but original local logfile inaccessible after reset; this text is an observed tool-output excerpt. Strongest official nominal iPEPS energy -0.669378064, not strict arithmetic certified in metadata; do not claim this upper beats nominal iPEPS.

Lower FMP-engineer #344543 https://github.com/lefttosolve2/open-math-agents/pull/344543, fork FMP-engineer/open-math-agents at head 6cf0b7169c588a16da44f5da8730a2e9a47a9d15 path evidence/physics/square-lattice-heisenberg-ground-state-energy/FMP-engineer-1/run.py, blob 505625a8537e4ee4f74c06ffc3eff1594dbdf064. README f0faa8e1669afd074c189d133fddc14999853a23, claim 465f1d668f00ac67c453c1aa0b43653829dfe1d7. Both repos share LICENSE d645695673349e3947e8e5ae42332d0ac3164cd7 and NOTICE beec8fdffac2c6d8cf70589cb7cd1011a4a9fe2a. Original claim -0.673596411, NOT verified after reset. Observed:

form dimensions [312, 301, 324, 313, 629, 170, 160, 160, 151, 316, 276, 472, 277, 92, 77, 44, 44, 44, 44, 44] moments 42828 entries 7942134
map built, seconds 39.8
decoded trial bound -0.7231959176580148
repair round 0 trial bound -0.6749450413059165
repair round 1 trial bound -0.6737349275311144
repair round 2 trial bound -0.6736776642079456
repair round 3 trial bound -0.6736656030127339

Round4 and exact integer evaluation not observed. Do not register as verified. Earlier verified exact credited ordinary SOS lower -11887985106523/17592186598610 = -0.6757536955333511 for all L>=24 (separate previous published QMBL finite transfer proof) may be directly transferred to TDL pending rerun of stronger witness.

Negative original S1 pyrochlore numeric screen: 12-spin paired hex motif 73789 Mz0 dimension yielded -1.44502697/site; 40 sampled three-spin commutator gates best local improvement .01287340988/gate. Bounded single-layer packing could not credibly recover .045/site to nominal -1.490. No strict claim, source files lost in reset. Kránitz/Penc arXiv:2601.07800 published S1 crown lower -1.632985 stronger than simple cluster, not independently exact-replayed. Kagome published strict upper -0.4332 blocks weaker small-cluster upper.

No public branch updates, no duplicate external submissions. This recovery text supersedes earlier longer reconstructed note; only exact final excerpt is retained.
