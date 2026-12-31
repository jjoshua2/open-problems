#!/bin/bash
set -e
python prepare.py >prepare.log
./fiber prep >prep-fiber.log 2>&1
cmp symbolic.tsv symbolic-new.tsv
python potential.py >potential.log 2>&1
python symmetry.py >symmetry.log 2>&1
python proposal.py >proposal.log 2>&1
sha256sum proposals.json target-p.tsv raw-vectors.f64le u-vectors.i64 midpoints.f64le base-diags.tsv F-rows-receipt.json current-lower.tsv parent-ticks.tsv target.json rotations.i64 > TARGETS.sha256
./fiber factor >fiber.log 2>&1
cmp symbolic.tsv symbolic-replay.tsv
sha256sum -c TARGETS.sha256
python residual.py >residual.log 2>&1
./dense >dense.log 2>&1
