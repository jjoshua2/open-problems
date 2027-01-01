# N3 ω=.28 harmonic quantum dot: finite auxiliary spin-only polarization crossing

For the literal three-electron 2D Coulomb harmonic dot, ω=7/25, let **H_h=H−h S_z** on the full three-electron spin Hilbert space, with ℏ=1 and h in total effective Hartree H*. This auxiliary spin-only Zeeman term is not an actual orbital magnetic field (no vector potential, diamagnetic term, g-factor or spin–orbit interaction). The exact ground energy envelope and its slope are

E_min(h)=min(E_0−|h|/2,E_Q−3|h|/2),

with E_0 the prior unique-per-orbital-sign S=1/2 ground and E_Q the lowest S=3/2 quartet. We certify

- **h_c = E_Q−E_0 ∈ [0.044222120334009,0.134049102368745] H***.
- 0<|h|≤.040 H*: guaranteed doublet, S_z=sign(h)/2, two orbital ground states (L=±1).
- |h|≥.150 H*: guaranteed fully polarized quartet component, S_z=3 sign(h)/2, unique ground vector (L=0, COM0, odd reflection).
- Exactly at |h|=h_c, three independent ground vectors (2+1), with mixed-state expectation in the branch interval; h=0 has four ground spin-angular eigenvectors. No claim locating the exact crossing more precisely or determining the zero-field first-excitation spin.

Both fixed branch separation reserves .004222120334009/.015950897631255 exceed .001. The earlier crossing upper .245176656593482 narrows by .111127554224737 H* (old width .200954536259473 to .089826982034736).

## Stronger quartet upper without refitting or purity assumption
Prior exact ground [2.1496106,2.232169955439544] H*, quartet lower2.276392075773553, prior pure-area upper2.394787256593482. The archived 74-dimensional COM0 L0 reflection-odd pseudoscalar trial has exact directed Rayleigh quotient [2.283659702368744,2.283659702368745] H*, and may contain both spin irreps. In the S=1/2 reflection-odd L0 space, exchange forbids K0 and the sole K2 oriented area is fully antisymmetric and belongs exclusively to S=3/2. The full K≥4 radial comparator gives doublet floor2.397582417097251 strictly above that trial. By commuting spin sectors and convex expectations, at least one quartet component has expectation no larger than the total trial, so E_Q≤2.283659702368745. This is not a pure quartet trial or exact eigenenergy equality. Improvement≥.111127554224737 H*, fixed .100 gate passes. This also does not imply the true zero-field first excitation is quartet. Prior rank/minmax certifies one spatial lowest quartet branch; at nonzero h only the extremal spin projection is selected. Full N=3 spin irreps S1/2 and S3/2 exhaust the problem, hence exactly the two ground branches above.

## Independent exact check and reproduction
Source literal Git blob 168bd1f8022dfc3d24c6d3b4f17c855a33a78eac matches official main/pin8f93cdc52874c5da118c520485f6ce9b5d2eda16. Both independent scalar implementations froze their own exact source and results before comparison. All ten input SHA256s, enormous raw N/H and scale integers, both reduced quotient fractions, outward ticks, all gates, branch endpoint differences, widths/multiplicities match exactly. Author under one CPU,128MiB,16MiB 133.395s inclusive; independent read-only CPU/AS/timeout, peak11648KiB, sole actual runtime .002423s, inclusive source/control/review within300s. No solver, new integral, fitting or physical field simulation. [Independent final exact comparison](PEER-FINAL-COMPARE.md).

The complete author archive contains original sources and manifests. Verify `sha256sum -c TRANSPORT.sha256`; extract `author.tar.zst` into an empty directory and verify original PRELOCK/PRECOMPARE/FINAL-INDEPENDENT. Independently check the same original source bytes from its sources/ using portable `peer.py` (only source directory and elapsed replay deadline parameterized from original frozen source e45a3bc8289d2d7d1e84e42dd59ba6b022a18406013d73bf33e033881ac56ae6), under one CPU/128MiB. Example from proof directory after extracting author archive as ./author: `N3_PINNED_SOURCES=author/sources taskset -c <available-CPU> prlimit --as=134217728:134217728 -- python3 -B peer.py actual ROOT-AUTHORIZED-FROZEN-PRELOCK`. Independent actual and generic receipt excerpts omit only private storage references; their original exact hashes are recorded and the actual output JSON remains unmodified.

No new ground endpoint, actual experimental magnetic response, infinite-system order or official energy score.
