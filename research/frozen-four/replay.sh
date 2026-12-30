#!/usr/bin/env bash
# Run in a fresh directory beside blind-triples at the study revision.
set -eu
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
node transfer.js >gas.jsonl
for j in dimer pair a b c square chain P PO; do
    python lattice.py "$j" >"$j.jsonl"
done
: >raw-chem.jsonl
for n in 30 50; do
  for r in 1 1.2 1.4 1.6 1.8 2 2.4 2.8 3.2 3.6; do
    python pairs.py "$n" "$r" >>raw-chem.jsonl
  done
done
cat gas.jsonl a.jsonl b.jsonl c.jsonl square.jsonl chain.jsonl P.jsonl PO.jsonl raw-chem.jsonl > predictions.jsonl
python validate.py
python score.py
