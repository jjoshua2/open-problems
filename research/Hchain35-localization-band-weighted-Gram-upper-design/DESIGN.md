# Hchain35 source-only transfer triage: fixed localization-band AO selection plus finite weighted Gram
Verdict PROBABLY for the 24 larger-basis single-AO cases (especially QZ/5Z), UNSURE for the 3 contracted VDZ R2.4 and 8 closer/longer STO6G extensions; one fixed 35-row test with >=24 independently matched negative first uppers as success. No new target arithmetic or actual reservation. Current exact research-index 566a11425b8298f495f573ec9eadb644663370b9, full claims tree3a6a706af620fc0b8399735e54d91044dca56cd0 (1674 untruncated). Since previous full Hchain audit only unrelated Boys F0 and closed Wigner and both closed prior Hchain14 claims changed; relevant active continuum/basis:none and long H70/102 1/1.4 bohr, P200/multiplet and continuum triples claims disjoint. H30 R2 STO6G previously failed/closed disjoint, H2 STO3G unchanged excluded. Current upper Git c939b663a1d64ae0597a03330ad4e990e3b898a2 exact all35 literal IDs absent, historical explicit H20 R3.6/H22 R1.8/R2.8 distinct, older STO6G dense/separated and PQGT lower-only. No archived stronger compatible upper found in source scope; root refresh mandatory before any separate reservation. Official data main05ae8fd7ab5a4e4baf336d4f658590397ecec1fc exact catalogue directory 248 names. Source bytes from pinned tree metadata only; no target numeric rows read in this triage.

## Fixed new trial rule
One prospectively fixed local AO per site, no energy selection, geometry-dependent fit, switching candidates or use of raw benchmark energies. For cc-pVTZ/QZ/5Z, choose the largest literal *uncontracted coefficient-one* H S exponent in closed band [1/4,1], not previous nearest1/4 donor. Exact PySCF v2.15.0 source:
- cc-pVTZ Git d7500e428cf8d0a78c77d00dbf66a43ed073332a: .3258000, same donor but tighter finite Gram than old infinite geometric envelope.
- cc-pVQZ Git f3a8b45103d7bde4e2b4f589b5cc1554aad56a51: .7977000 (old .2581000).
- cc-pV5Z Git 471d49b20d7d74bdf01506a0271cdd446c7e2d0b: .4655000 (old .1811000; literal 1.283 above band).
Rationale: K0=3alpha/2, A0=2sqrt(2alpha/pi); isolated K0-A0<0 for alpha<32/(9pi), hence every alpha in band is rigorously attractive in isolated limit because pi<22/7<32/9. Largest alpha in the band improves same-spin localization and overlap, at possible isolated-margin cost; no guarantee finite pair/Gram correction stays negative. This is a rational basis-dependent fixed localization intervention, not fitted target alpha. For cc-pVDZ no literal uncontracted S in band (only .122), use fixed first positive contracted S column (.019685/13.01, .137977/1.962, .478148/.4446, coefficient/exponent) previously certified Hchain9. For STO6G use fixed first positive six-primitive contraction exactly Hchain14. All in original literal full named finite basis, no continuum leakage, uncontracting of contracted shell or source replacement. PySCF mole.py v2.15.0 Git32990670de9edf0bb00e13abc14782d40d19c141. Source literal H S column proof and equivalent normalization from archived verified Hchain14. Exact donor higher-basis H shells authenticated source-only above. No choice after seeing outputs.

## Unified finite weighted proof
Treat single primitive as one positive weight. Normalized primitive overlap and contracted weight w_ij=d_i d_j s_ij/C, beta=alpha_i+alpha_j, mu=alpha_i alpha_j/beta. Fixed spin-alternating determinant in open equal-spin chains. Independent outward exact finite same-spin overlap s_m=sum w exp(-mu (2mR)^2), max complete finite row sums eta<1, a=(1+eta)^-1,b=(1-eta)^-1. Same PSD projector sandwich and signed direct-exchange inequality already independently verified on Hchain14. K0=Σw 3mu,A0=Σw2sqrt(beta/pi),J0=Σww'2sqrt(beta beta'/(pi(beta+beta'))). Weighted attraction tail e_l=Σw exp(-beta(lR)^2). U=N[bK0-aA0+(b²-a²)J0/2]+Σ_{l=1}^{N-1}(N-l)[1-2a+b²+2a e_l]/(lR), exact whole physical Coulomb and repulsion, no omitted exchange self or pair orientations. Mathematical upper analytic formula interval, not exact energy. Direct source-only extension of already validated Hchain14 method across one/three/six positive primitives and new fixed localization band. Directional proof controls each shell selection, exact first contraction, p=1 limit, full group multiplicities p²/p⁴, same-spin row sums and signed pairs, exact special source decimal and ledger factor. No energy calculation yet.

## Fixed roster, exact source blob and source bytes from pinned directory
Hchain/chain_10_O_R2.4_ccpvtz | b98d005cb48e48206e63049cafa40c3e5ddbc9b9 | 69679
Hchain/chain_10_O_R2.8_ccpvtz | 709297938539576d15c399a92981c38340c3eecc | 69865
Hchain/chain_10_O_R2_ccpvqz | a45c9a16c359d469fcdd2f33f62343638d7fce35 | 56158
Hchain/chain_10_O_R2.4_ccpvqz | 90f464e1be6383dbbc6dcbe14fab578a29af0e2f | 56161
Hchain/chain_10_O_R2.8_ccpvqz | 2ad61b06f5e17817c3fbc0257edcb1afb1f59e07 | 56181
Hchain/chain_10_O_R2_ccpv5z | b53f1d21dc81a5c054faf20749eae8d6996cb429 | 18984
Hchain/chain_10_O_R2.4_ccpv5z | a0d3e13a99db4e3ac9151ece790ac8de16948ee6 | 19016
Hchain/chain_10_O_R2.8_ccpv5z | 748c0076896df60771f6ccc2a808aaa7755b12ea | 19005
Hchain/chain_10_O_R2.4_ccpvdz | 2948d93a325b78745810e3443d0590ea101f7001 | 81242
Hchain/chain_30_O_R2.4_ccpvtz | 2f7ac73942a3897c472062aab332286aed63da2c | 32681
Hchain/chain_30_O_R2.8_ccpvtz | bf1273a40c3848a679362e81a764f38aeb4a591e | 23059
Hchain/chain_30_O_R2_ccpvqz | 752a24f20a6cfcacf36e5087d8f5e002b2ea08c9 | 27454
Hchain/chain_30_O_R2.4_ccpvqz | 7976fa31d30785a32b14fcdea82d0726946377c6 | 28389
Hchain/chain_30_O_R2.8_ccpvqz | 8ff13a3d06ec950b8aaed56112e530a2ca01f445 | 18830
Hchain/chain_30_O_R2_ccpv5z | 705477cf4a044eeb4975162f6f1468b78350c3fb | 10138
Hchain/chain_30_O_R2.4_ccpv5z | a206dd5ca85edd0bb4ad8edc6a02e3c5d749358e | 10796
Hchain/chain_30_O_R2.8_ccpv5z | 8dfe9ffea0b10b1e15ed123ae261e284f36128a6 | 10797
Hchain/chain_30_O_R2.4_ccpvdz | 4a7448bf3f5b00af79688becf7b1d4bf450315b2 | 47842
Hchain/chain_50_O_R2.4_ccpvtz | 8c02ec7f0b9c7e9b9ab5483bc3ab592b03eb0dbf | 27990
Hchain/chain_50_O_R2.8_ccpvtz | 2c6904ba6f2db9fbc801f556ce6dce6785f1eb6e | 18828
Hchain/chain_50_O_R2_ccpvqz | 55f82b6a04f870981b334e78e27b0a3df054c26b | 23684
Hchain/chain_50_O_R2.4_ccpvqz | 4d5c9d51c2e0cd46c6440b555a7bfd4e1207cd33 | 19960
Hchain/chain_50_O_R2.8_ccpvqz | 77b9a82657dc22d004c997bfdbacfc4ae16af33f | 14535
Hchain/chain_50_O_R2_ccpv5z | 5c172f5362c685bbc11aa7cedcc805fee12d336b | 10796
Hchain/chain_50_O_R2.4_ccpv5z | 5f52d1a2eaf2f00f9ccb7082c7f549ab73659fcb | 10804
Hchain/chain_50_O_R2.8_ccpv5z | dc552be3df8ab76b2373c3cb38bc08903a4c7d15 | 10804
Hchain/chain_50_O_R2.4_ccpvdz | 0acfe5b97b627263ed65cef435626b57e4ce3b88 | 43182
Hchain/chain_10_O_R2.8_sto6g | 8a68426fd073febbdba56aba106221c9591a9f50 | 116394
Hchain/chain_30_O_R2.8_sto6g | eb5c786353337ebb41cfd4f918828063b235db71 | 43771
Hchain/chain_50_O_R2.8_sto6g | c470ce1180b3b2a85bdfdeb395dc01abaf740f22 | 68631
Hchain/chain_70_O_R2.8_sto6g | c1214ed31ca5d93f684e401f7333d67b6cc5f5e8 | 4978
Hchain/chain_102_O_R2.8_sto6g | 4d006df6b1070ff019cde931437c5cd645b4eb80 | 4942
Hchain/chain_6_O_R2.83459_sto6g | 6848074eb1499dbcd32812eae50c4f82fcac7ae2 | 141367
Hchain/chain_8_O_R2.83459_sto6g | 2519bd3fe43ba7d3a0c01344b61354d7f1fa4b4f | 39845
Hchain/chain_10_O_R2.83459_sto6g | 65708dff382856439ebf86adca39b7683033df03 | 14459

Source total1,271,247 bytes single set (2,542,494 twin), max141,367 bytes. Literal N10/30/50 high basis 24 (TZ R2.4/2.8; QZ and 5Z R2/2.4/2.8), VDZ N10/30/50 R2.4 three, STO6G N10/30/50/70/102 R2.8 five and N6/8/10 R2.83459 three. R2.83459 in filenames must use exact physical magnitude from raw JSON decimal, not ID. All raw source twins and N/R/spin metadata must be reauthenticated in prospective binding before any actual; no target values read now. Exclude smaller distances and all already explicit rows. Full source byte ceiling newly measured from metadata, not an actual proof timing. 
## Fresh fixed admission and evidence
One CPU per independent lane; separate prospective 120s GENERIC/240s TARGET, combined1200s inclusive reviews, AS/RSS128MiB scratch/FSIZE16MiB/evidence14/free32. Before any actual require independent source review, genuine generic controls/source-shape and one fixed full synthetic six-positive primitive N102 open equal-spin at three unrelated distances below2.0 only if predeclared Gram SPD toy (small coefficients for diffuse primitives, positive toy exponents; fix exact rational values in reviewed binding). Better use prior synthetic six exponents/coefficients with new fixed R below max target minimum 2, e.g. 15/8,31/16,127/64, but no claim toy SDP until actual; fixture failure is nonadmission, no retune. Pilot full 51 same-spin sites/50 positive separations and 101 weighted attraction rows, 21/231 group census; all 3 complete directed proof/raw twin writer, pad >=142000 bytes, real durable initial/raw read/write/rehash/flush. Q=2*(35 max proof+70 max ingress+35 max writer)+10s <240 actual, own remaining>Q with both original clock/resource review. Evidence projection **both lanes** actual stage +35×max canonical full proof ROW bytes +65536; separately measure whole durable raw source-pilot writer timing fully (not omit bytes/time); already-written synthetic twins counted once in current stage. Old Hchain14 B used full pilot record incl redundant source strings as each target row budget; multiplying that by35 could deterministically exceed14MiB although target writes ROW only. Here reviewed exact measure actual canonical full ROW, no proof data removed, live actual row/summary bytes bound budget and actual aggregate <14MiB, all source+raw pilot retained. Source-only metadata suggests static source twins2.54MB plus registry/basis/code and pilot manageable; no actual timing/size admission assumed. Exact raw row per actual case, independent verification of both interval overlap, max valid outward12 decimal tick and factor N, prior lower<=unrounded upper, binding success >=24/35, retain nonwins; no optimization, no upper registration without both native0 and independently reviewed complete scope. No repeat of Hchain14 failure or old pilot reuse; source-only fixed schema mutation control should pass through immutable expected coverage context, not mutated raw ID, and exact actual per-source coverage pins. Current absence and claims recheck just before separate reservation.
