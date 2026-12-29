set -eu
# PYTHONPATH points to the unmodified QMBL v1.14.3 verifier.
python parity.py out/c-*.npz out/direct*.npz out/valid-*.npz out/p-196-two_0.48_bc11.npz
