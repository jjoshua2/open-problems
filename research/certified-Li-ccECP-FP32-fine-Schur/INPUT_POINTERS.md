# Immutable source and predecessor pointers

All necessary source bytes are included in `inputs/`; these immutable object IDs permit independent retrieval or authentication from the actual Git repository without relying on file names alone.

- Official QMBL catalogue commit f98923b811e2e8b76bb8ffd1bcebd13217828984, `data/Atom/Li_q0_s1_none_ccecp.json`, source Git blob c93ffd76a1e568fad24e16663a9b10374efadeb4 (`inputs/source.json`).
- Research index prior package `research/certified-Atom-Li-scalar-ccECP-full-continuum-interval/`, original checked-in immutable blobs:
  - coefficients `ccECP.dat` 47de56dd165149bedb1a3bd5a1eef1a93139b889
  - `source.json` ad40a96ea16a2c31469b83ba0b0787b388adbfb5 (`inputs/source-old.json`)
  - `ecp.tar.gz` 8c3f33ac30944577dda86bdfa45dd2248fbecb69
  - `verify.js` f55bbc51991ca121ea2704a499bbf70994a551ed (`inputs/verify-old.js`)
  - `proposal.js` 4496bdb4642db5272f5ef23f8598c38a2fa06328 (`inputs/proposal-old.js`)
  - `q-fine.json` 7e8b547cbf70ba960a9dc8eeb5deffd30b239449
  - `q-coarse.json` fbed23324a23b830a7e2dffcfdf7beae3a6d5c3e
  - `rows.json` bab5ad4ffab5dacf3d8119035b3a27f00e30bf34 (`inputs/rows-old.json`)
  - earlier independent checker 459a8c6849703624dd89f812ea200d73e5adc182 (`inputs/peer-old.py`, name retained; actual content JavaScript)
  - earlier independent rows b59ac9fe06bc1976edbf6c01c3eb4fb3bc18585b (`inputs/rows-peer-old.json`)
- Current Li32× design reservation f134dccd989c96bebe8165311d02d3a5672a8a6f, clean audit65f743c2bad70a60080c0e7335a935c00d709a98485ba56c4c6f5a3cc0d7613d, design manifest1046debe9bb18bf6b8bbdacce463f8ab9bf886f439eac565518af7228337fac3. Exact original inputs and code all bound by PRELOCK.sha256 and original author FINAL.sha256.

In a clone containing the relevant objects, `git cat-file blob <object-id> > <desired-file>` reproduces each exact byte stream; verify via `git hash-object` and original manifest. Older independent code filename extension may be .py but the contents were JavaScript, so use Node if invoking it; no invocation required for the new exact archival replay.
