# Independent Lane B W6 generic terminal review — INVALID, original claim closed
Read-only review of existing generic-only receipts; no fixture execution, no target calculation, no packed decode, no access to Lane A target data. Reservation 19c8f3a7595cb55300cc93c189551280b20c6836; fixed CPU7 absolute START1798797513 HARD1798804713. Original independent source review and generic release were conditional on meaningful exact nondegenerate controls and complete representative shape/PSD/receipt resource measurements, with both lanes passing before any physical authorization.

## Immutable source and authorization
- CLAIM.md SHA256 78d65a7d97137d2a67015c65ab16e5f2c552bf5002aec992c59430490f4727e3
- DESIGN.md c3139f6503bd984a478b463c2e1b544e02bb6525fd04d9f50d88cb3a82b1c7b2
- REVIEW.md 024b5d03c8a00ae3d8d512ed180191db17fccd548e363e16389f93c445f2203b
- source/run.py b949ae24c8cbd3134ec07051d1485333a84f8c85c2e831d56309c30c66683613; source commit fd8f9fcc586661ca7d66f60c1cfd20778a79a24a.
- laneB_core.py ff2c5eb35cc791f5eeb509c5ab58483dd7981dfe6ce222b09932c650c0b37a29
- laneB_driver.py c2b6a3815936f0cb872e6c956cde4ac712f88ee9815c1f67def920c9adf587ac
- laneB_explicit.py 5c803e6f8a9d8d6d7ee5d1ec7a1f03a7a46ea2b35aad740af81f2f3999921344
- laneB_generic.py 99d15b2cbd301f44ec128b77f3883b00b72fb15305cd5c26fe4183a49062cf9d
- laneB_runner.py 5305261a1ecf0d3c9528bcf7c45b518ad7d5ed37d910fa8ae5050966e6739a1f
- CENSUS.json 5fdf8697d12edd65b1c59f27fa5bc6e0c5cff8fd6405c4ae94cad0048a2b1b04
- V4-LEDGER-BOUND.md 46288b64d3d9b4ee654c803a93e4c0dcd48e82875cafd41f860db666b8955b34
- RUNTIME-PINS.json f6b11af87a415400f34b9379be0c26b6a330f7730102d63c97df46e8250df22f
- GENERIC-PRELOCK.sha256 c8212a6672f678aeea920cd7fae6c7b557ccaf7c81805ca32223d6d7cde5d5d8; 39/39 manifest checks passed before launch.
- GENERIC-AUTHORIZATION.json a655d610d234c4dc7ebc7e388c476d430324d86b8232d2f5f496e20583e23189, exact root token ROOT-AUTHORIZED-GENERIC-ONLY and claim/prelock/source/census/CPU/clock binding.

## Original generic terminal custody
SHA256 relative files:
- GENERIC/RECEIPTS.jsonl c7b63588cfed25497ca805d6d536cb34529224f5052fc4263362917992ff6bc8
- GENERIC/STREAM.json acd5d60d520d47a61686e4426bcdead68489148aac0b6dce8b992ff7999037f9
- GENERIC/TERMINAL.json 182ade411e0009f01ddda8e13761a31cf866ab86a6d7e59367c115cba92eff0c
- GENERIC/CHILD-TERMINAL.json cb514106dc8ca5c0773a175d7d0317ede99bc9bc69e657d8714ff5a9f1d40b1d
- GENERIC/STDERR.txt b9d56b9bf5b84ddbe0056251656773ee72498796f95c994a2badfad70cd9d284
- GENERIC/STDOUT.txt e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855 (empty)
- GENERIC/LAUNCH.json 84e72ccf3ce07e7d9c61f5b0e13e2089872f718cbc3b652135ff2a2be508e827
- GENERIC/RUNTIME.json 6d7df28144a0e92c6d71507109cd45e473ff21e88f523cb90f23b43db2b1c5c8
- GENERIC/MONITOR.jsonl 80a3f7cea4febeedd69f30b139420b299c479ef211392c86d355231a082c2f09
- All 12 raw 32-byte 2×2 generic PSD factor files (cut00/reset00 through cut05/reset05, sequential indices0000–0011) individually SHA 5e2d92b164a53235229e572cbdee104e3c14f27c17dde5cb209ba1da81549969. STREAM confirms 384 factor bytes and 12 factor files. No GENERIC/RESULT.json, PHYSICAL directory, or generic final manifest existed when this read-only review completed; root may subsequently freeze immutable archive.

Exact stream census from independent JSONL read: 14,427,892 bytes, 12,898 lines. Counts: primitive7748, contract5006, generic-bond36, rdm-norm32, gram-proof20, gram-rows20, psd-proof12, psd-rows12, disjoint-slice-cover12. The 36 generic bond IDs are distinct. All 36 have exact rational reference 0 and actual point 0; all satisfy their reported interval error enclosure. The maximum recorded error is about4.94e−8. No claim is made about changed-word counter, which was not emitted before failure. The all-zero exact reference independently suffices to fail the gate.

Terminal exit1; end1798799450.7411284; result_sha256:null; terminal AS254013440B, HWM113078272B, sampled peak RSS107032576B, scratch final before receipt16649916B, 2667 samples. Child terminal FP=1 at end1798799450.632524. This is not evidence for representative large-shape capacity: the benchmark was never reached.

Exact traceback laneB_generic.py line230 in full_motif(): req(changed>0 and any(F(z['exact'])!=0 for z in out),'degenerate reference'). The original condition is meaningful protection against an all-zero fixture hiding sign/layout/phase failures. The earlier independent Clifford-word oracle did compare all36 bonds, but the exact generic fixture was uninformative for the designated nondegeneracy requirement; this does not establish a tensor-cone arithmetic error. The later generic_extra_negatives including parity mutation, benchmark_all dense D208 PSD/receipt I/O and all shape categories were not reached. Therefore Lane B generic INVALID, no result, no capacity PASS; independent A PASS cannot satisfy the required dual generic gate. No permission to launch physical or rerun old claim; archive the failure and preserve original gate unchanged.

## Separate prospective source-only correction idea
Not a trial or reservation. Keep the original zero case as a declared zero control; add mandatory analytically nondegenerate small stationary fixture(s) rather than dropping the gate. A concrete exact D2 diagonal latent-bit source uses A0=Q diag(1,0), A1=Q diag(0,1), all cuts diag(3Q/4,Q/4). Exact isometry and positive stationary reset slack follow since the channel preserves diagonal cut, and the two latent values have nonzero bias. For this fixture adapt bad-stationary-cut negative to a different positive trace-Q cut (e.g. I/2). Each strip has a constant classical latent bit with expectation of Z=1/2. Choose layer0 and1 nontrivial swaps of equal-strip column inputs (respectively positions0↔2 and1↔3), preserving constant strip bits. Odd column gate swaps positions0↔1 within bottom strip; even column gate CNOT0→1. On the canonical bond (0,4)→(0,5), the even column CNOT maps equal bottom bits (B,B)→(B,0), hence ZZ expectation1/2, whereas swapping odd/even gates yields (B,B) and ZZ=1. The existing diagonal contribution coefficient1/4 gives exact observable1/8 versus1/4, with off-diagonal terms zero. This is a source-only analytically discriminating parity sentinel, not an engineering timing claim.

That diagonal test alone does not exercise nonzero XX/JJ/XZ/ZX; retain nontrivial real Clifford source plus predeclared exact Bell/H pair anchors with individual nonzero signed Pauli components. For example an H⊗H followed by control-target CNOT produces the two Bell states Φ+ and Ψ− on the first pair conditional on the latent bit, with XX and ZZ expected1/2 and JJ expected1 in the stated J=iY convention, and an added H on one measured spin plus spectator H rotates to crossed components. Require independent per-term anchors and actual signed mutation detection, not cancellation in one aggregate. Independently derive all fixture exact expected values on paper before any new release; use actual new fixed reservation, fresh complete generic pilot and unchanged physical gates if owner approves. No retrospective reuse of timing, no target selection, no gate weakening, no physical publication.
