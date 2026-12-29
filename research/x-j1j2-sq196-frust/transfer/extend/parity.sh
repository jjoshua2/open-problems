# Independent dense JAX and verifier Hamiltonian checks on every holdout.
# Use the upstream environment with qrec_verify on PYTHONPATH.
set -eu
for p in out/hold-*.npz out/test-*.npz out/pure-*.npz out/resid-*.npz; do
    python parity.py "$p"
done
