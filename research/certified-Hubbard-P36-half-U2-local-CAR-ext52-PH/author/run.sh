#!/bin/bash
set -euo pipefail
sha256sum -c INPUT.sha256
cd struct
python -u solve_fixed.py > solve.log 2>&1
sha256sum candidate.npz > CANDIDATE.sha256
python -u exact_finite.py 6 2 18 ext52_ph candidate.npz exact.json > exact.log 2>&1
