#!/usr/bin/env bash
# Run in a fresh directory beside blind-triples at the study revision.
set -eu
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
node transfer.js >gas.jsonl
for j in dimer pair a b c square chain P PO; do
    python lattice.py "$j" >"$j.jsonl"
done
for r in 1.8 2; do python large.py 30 "$r" >"h30-$r.jsonl"; done
python chemistry.py 30 2.4 >h30-2.4.jsonl
for n in 30 50; do
  for r in 1 1.2 1.4 1.6 1.8 2 2.4 2.8 3.2 3.6; do
    if [[ $n = 30 && "$r" =~ ^(1\.8|2|2\.4)$ ]]; then continue; fi
    python pairs.py "$n" "$r" >"h$n-$r.jsonl"
  done
done
