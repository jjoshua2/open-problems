# Standalone SC14 rs=.6 exact Rayleigh replay

Based on independent complete matrix replay by 529_verify, frozen manifest ceea5df6d1ca67f6434ac5c94d048ac49e13f337. Package setup only; no new optimization. All local file bytes pinned by Git blob SHA1. Copy the following blobs into the named files (exact raw bytes; source.json from official quantum-many-body-leaderboard/quantum-many-body-leaderboard repository, other inputs jjoshua2/open-problems). The executable then requires no network, external packages, Python, numerical eigensolver or filesystem beyond inputs. Standard Node.js builtins fs/path/crypto only. 

```sh
node replay.js .
```

replay.js 75dc04741991feb72acb30356f02dde2e923b84b
- cid.json: 27efdae4d1bbbbab5bc2790aca142515beba1bae
- prior-small.json: 5185bd78c67e3af89c75fad45db77bc294915158
- matrix.json: df0360aba85be6ba830498d5fccedf589f10a451
- q.json: fff5b3354379c98852ff2e9c63fd44e273bdfffd
- constants.json: 70e8e64264ceed8314470f6bd3c3aedaea9f2b4e
- rows.json: fc2b9707e8f39e9193d2a0cc45e6d5b187007431
- old-constants.json: 93cbe8a8ac640f9d320ec6c7aadff4d1bcc9b4b9
- source.json: 08a58723325adeec67d3bf44093a9ee07e471318

Regenerates all304×304=92416 signed integer matrix entries, not just new block. Every 17213 determinant checked for fixed species, momentum and signed symmetry. Stored matrix is only a comparison; independent checker freshly builds all rows by ordered CAR (including all previous 177×177 dimensions), computes exact full norm/kinetic and shell contractions, independently derives tight cubic Ewald constants and outward intervals. 39358 nonzero representative entries including diagonals. Final total interval [31.042483647558,31.042483647566] Ha, upper/e=2.217320260541 Ha outward at 12 decimals. This is a Rayleigh value in explicit fixed finite support, not a certified lowest eigenvalue of the restricted space, not exact ground energy. Mathematical independent core evaluated directly in hosted JS and matched; no claim local Node execution occurred.

Source actual official pin 8f93cdc52874c5da118c520485f6ce9b5d2eda16 current same bytes. Historical #44 U31.048735123 total; reevaluated VMC31.058980075±.00637267460068. No new external publication or acceptance claim.
