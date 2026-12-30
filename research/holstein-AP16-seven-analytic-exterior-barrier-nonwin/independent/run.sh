#!/bin/bash
set -euo pipefail
(cd /tmp/ap16_seven_analytic_barrier;sha256sum -c /tmp/ap16_seven_analytic_barrier_peer/AUTHOR.sha256)
(cd /tmp/ap16_seven_analytic_barrier_design;sha256sum -c /tmp/ap16_seven_analytic_barrier_peer/DESIGN.sha256)
sha256sum -c INPUT-PINS.sha256
(cd /tmp/ap16_weighted_seven_pair_peer;sha256sum -c SHA256SUMS)
python algebra.py > algebra.log 2>&1
python prior-count.py > tail.log 2>&1
python prior-finite.py > finite.log 2>&1
./audit > audit.log 2>&1
python check.py > check.log 2>&1
