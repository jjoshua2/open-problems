# Independent actual generic FCC nearest-image replay — PASS

Scope: generic integer geometry only, claim 43e2b12dec746b02a1f43874663c5ca10a46016c, X-FCC-nearest-image-generic-tie-controls, exact current index and open claim read back. Q-15/Q-25 physical-state ownership unchanged. No target configuration, sampled state, derivative, kinetic, float, or record conclusion.

Custody. Original PRELOCK.sha256 SHA e7799d086cf61db8f71f39395c73a003bc62de036aef071acadf67c9834cfe69, all 3 entries independently hash-checked (geom.cpp 2bde9daf6c77e9240892507c4c2f7ce4d51430899be29e9da04c7f39e652ddfa, independent.py 6648878616a9141f4a7984e605709c52e0a6057e866d6601630447b63ec74d27, run.py 928206374e13cff846f788f4c234de1b96ad2119e1d94469ba4d86925413ba05). Final manifest bdb9657962c139e89dbd6805c555765506d880de9fa229d13838f3150a22534a all 2 exact entries (actual.jsonl 5e483c520eaee61966464a37ede40af1a5da4628f4601068cb6063aaacc0b8ae, runtime.txt 970a1082c13547393baea5036cbdac596231caa5678de34f92d926cc22841c63). All independently received source and receipt bytes agree the archived manifests. Native compiled geom binary SHA212ddd8960a6def629f26568f8b9426038aabe5a6a9b73e3b1d683ce91a7fbd1, not itself in original final manifest.

Source review. C++ implemented first-index minimum rule, actual fixed legacy mutation, exact 13 centered image oracle; Python independently enumerated 4 conventional FCC cosets, including all nearest integer images in each coordinate. Both check lattice displacement parity, exact distances, multi-nearest not inside cutoff, fixed translations/every signed permutation, and literal two-equal/all-equal controls. C++ assertions are explicit req checks; Python launched -I -B, no optimizations disabling asserts requested. Root actual compile, native and Python all exit0, stderr empty; compile .4808798620069865 s, native .03191492000769358 s, Python2.6915209209983004 s, elapsed3.2047215530037647 s. Child HWM37248 KiB <64MiB, subprocesses bound CPU2, prlimit AS128MiB and file2MiB, actual local total file bytes23059. Runtime g++ Debian14.2.0-19, Python3.12.16. This is an audit of the recorded resource receipt rather than a new external monitor of original processes.

Separate independent replay. V8 integer implementation, not executing either prior source or generated binary. For each original signed point a∈[-10,10]^3, directly enumerate lattice translations 10*(u,v,w), u,v,w∈[-2,2], u+v+w even. This search includes every nearest translation: any omitted component has absolute translation≥30 and displacement magnitude≥20, hence squared distance≥400, while zero translation gives ≤300. Count exact minimizers on original coordinates without the centered-oracle convention. Separately center using x−20 floor((x+10)/20); enumerate origin and three valid signed two-axis half shifts with stable first minimum among equal shift choices. Compare selected exact distance, lattice membership, and nonunique support to direct enumeration. For every signed axis permutation and eight predeclared FCC translations test selected exact distance and valid translation parity. Compare legacy strict-absolute-minimum mutation separately. Actual independent V8 result (1.9 s tool wall) matches both original implementations exactly:

| Exact count | Result |
|---|---:|
| Signed 21³ grid points | 9,261 |
| Signed axis permutations | 444,528 |
| FCC translations | 74,088 |
| Nonunique nearest image | 1,242 |
| Strictly inside cutoff squared50/400 | 6,615 |
| Legacy incorrect distance | 520 |
| Legacy spurious strictly inside cutoff | 240 |
| Sum of integer squared distances | 344,310 |
| Fixed negative controls | 2 |

Both literal controls exact: (8,4,4)/20 legacy36/400 vs correct56/400; (6,6,6)/20 legacy108/400 vs correct68/400. Extra independent diagnostic census: 600 legacy shifts violate FCC lattice membership/parity (not every defect changes squared norm); 240 legacy distances too low, 280 too high; zero true nonunique images strictly inside cutoff; maximum true nearest multiplicity6. All-equal no-shift may be a valid lattice vector but non-minimal. These finite, deliberately tie-heavy counts do not estimate frequency in physical samples.

Disposition: exact independent generic geometry gate PASS. Future corrected state/helper compatibility, numerical derivatives, local energy, production sampler, compiler effects and historical state incidence are outside scope and remain untested. No source or queued entry modification, no new target calculation, no re-submission. Preserve current root frozen source/receipt files and report only generic tie arithmetic.

Exact executed independent V8 source (with its original generic I/O adapters) is `independent-v8-exact.js`, SHA256 f90fc17d268d5c832c9ac80187c73082f7da4c7cd510efb82894ca5bd987ce4a. The companion `replay-v8.mjs` provides ordinary Node I/O adapter for reproduction; it was not part of the original executed V8 tool input. Original independent report before removal of private receipt context SHA09191c0a70926181c474e9e4d03e5e1d62f88ed0fa60bf5b2b454eb6448e720a.
