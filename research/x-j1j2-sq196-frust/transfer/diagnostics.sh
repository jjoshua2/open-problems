set -eu
# PYTHONPATH points to jjoshua2/verifier at ef72fc2531b5ccc99d86b4212b02b09378b9ffe7.
python summarize.py
python project.py out/p-*.npz >projections.json
