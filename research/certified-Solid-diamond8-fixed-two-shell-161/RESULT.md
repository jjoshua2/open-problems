# Fixed 161-determinant ionic response: hydrogen diamond rs=1

**Independently checked rigorous finite variational upper; not an exact ground energy or official leaderboard record.**

For literal QMBL instance `Solid/H-diamond-1x1x1_8_P_rs1_none`, the fixed coherent two-shell trial gives
- Previous certified upper: −0.008067611685754345 Ha/atom.
- New conservative exact physical upper: −163303953614575983435558667825669/3918387111851778766200000000000000 Ha/atom (approximately −0.041676319606257756).
- Raw official total upper: −163303953614575983435558667825669/489798388981472345775000000000000 Ha.
- Improvement 0.03360870792050341 Ha/atom (33.609 mHa/atom); strictly below fixed −26/625 gate.
- Active physical lower remains approximately −1.8970335339911055 Ha/atom. This is a still-wide rigorous energy interval; no phase or ground-state identification.

The 161 states include the reference and 160 fixed coherent particle-hole excitations in 168 spin orbitals, grouped by six shell/kinetic responses. Both independent exact constructions evaluated all 25,921 ordered signed kinetic, ionic and electron-electron cells. The complete matrices agree **byte for byte**, including zero imaginary terms. All states, phases, amplitudes, norm, grouped contractions, literal geometry (after relabeling the quarter-cell motif), and final directed total and per-atom upper agree exactly. The two kinetic conventions differ by a factor of two, accounted for before directed comparison. No new fit, optimization, or changed Hamiltonian. Both prove the same fixed physical upper.

The original frozen A target and independently checked proof are in [the original terminal package](https://github.com/jjoshua2/open-problems/tree/1e8a644c7415dfdd7710c7123102d013009cebd9/research/Solid-diamond8-161-original-dual-confirmation-terminal) (the first B failed the administrative historical-hull equality, not the mathematical matrix). The separately reserved B-only confirmation corrected the exact old conservative hull rather than its intersection, retained all original candidate mathematics and limits, and passed original independent generic and target gates. Old A and new B were kept independently frozen until crosscomparison.

Evidence and provenance:
- Original independent A target PASS SHA-256 `04b5ee3e67381300d2fd4b7834fadc241e87c943bc12192c951e8a3271e72ace`; A final manifest `b9b5d09126a4977af11019e12d857719070770f5040ecc864ea1d8f7c04587f5`.
- Fresh B exact independent full raw target PASS SHA-256 `e9ef1632c325e0942327d4506d854a2c6741377c062c0c06403f0a092a6dc81e`; B final manifest `c6fa8a9647a038df58348941dec23d8856248736ee300e87a0bd8e629a68e33f`; full exact raw audit implementation SHA-256 `2d1c2cdbb190fe8b2ee72ad4ba22b130b3d230bbf715e56897e214fed98ab007`.
- Independent actual B setup and generic PASS, target native exit0 and external observer exit0; no guards/residue. Native B target wall 3.136 seconds, not including setup/review. One CPU, original 180-second target and 600-second aggregate limit.
- Exact crosscomparison [JSON](CROSSCOMPARE.json) and [source](crosscompare.py), matrix SHA-256 `6870f7b477e1b5421dd8bebf182d24c147d028c7401b3c86ffa0ef3584c8e224`.
- Literal official data source main `05ae8fd7ab5a4e4baf336d4f658590397ecec1fc`, source Git blob `8f98c23305a4077f4639ceba70afa6f704ff4a39`, current canonical lower remains unchanged. B reservation `2fff17bada7519f49fd1f7bac0e833011c147d5d`.

Full B evidence archive: concatenate the eleven numbered files in [archive/](archive/) in order, then decompress and untar. Compressed SHA-256 `6589ae5ac3c858d00187ff2f9844dd52768da7ac3fe3fdd0510af44041c3c1ee`; uncompressed tar SHA-256 `8b5a09e444439869aa0019e302ddc9eec3aee130a5132b23fc53b4a67fcd1778`. Archive includes actual source, raw inputs, proof, matrices, independent raw audit, runtime/artifact receipts, and crosscompare. Three private review path labels are replaced in shared review documents only, documented in `REVIEW-LABEL-REDACTIONS.json` with original and shared digests; none of the scientific inputs or raw numerical proof bytes were altered. Original A archive is separate as linked above. The exact current upper registry row supersedes the old 25-state upper; upper-coverage count remains 1,069 of 1,868. No submission or official claim.
