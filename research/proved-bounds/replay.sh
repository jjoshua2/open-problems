#!/bin/bash
# Checks every proof again from this folder alone.  usage: ./replay.sh [PART]...   with PART one of
#   dots atoms holstein magnets chains squares wide range open entropy electrons bosons entropy_electrons electrons_wide ising gas hydrogen
# Output goes to replay/PART.log.  Up to 10 GB of memory.  Two hours on 4 cores for the first six parts, about three more on one core for the others.
cd "$(dirname "$0")" && mkdir -p replay build
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-4}
dots() { for w in 0.01 0.015625 1/36 0.1 1/6 0.25 0.28; do python3 quantum-dot/two_electrons.py $w 14; done; }
atoms() { python3 atoms-sto3g/atoms.py; }
holstein() {
  for p in polaron costs; do g++ -O3 -march=native -fopenmp holstein/$p.cpp -o build/$p || exit 1; done
  grep -v '^#' holstein/runs.txt | while read -r cmd rest; do
    echo "== $cmd $rest"
    if [ "$cmd" = ring.py ]; then python3 holstein/ring.py $rest; else build/$cmd $rest 2>/dev/null; fi
  done
}
chains() { for f in chains/certificates/*.npz; do python3 chains/proof.py "$f"; done; }
magnets() { cd magnets && for f in certificates/*.json; do python3 proof.py "$f" | tail -1; done; }
squares() { python3 squares/replay.py; }
wide() { cd squares-wide && python3 replay.py && python3 table.py; }
range() { cd square-range && python3 replay.py; }
open() { cd open-squares && python3 replay.py; }
entropy() { cd entropy && for f in certificates/*.npz; do python3 check.py "$f"; done; }
electrons() { cd fermions && python3 replay.py; }
bosons() { cd bose-hubbard && python3 replay.py; }
entropy_electrons() { cd entropy-fermions && python3 replay.py; }
electrons_wide() { cd fermions-wide && python3 replay.py && python3 lines.py && python3 tilted.py; }
ising() { cd ising && python3 replay.py; }
gas() { cd dilute-gas && python3 check/replay.py && python3 check/replay2d.py; }
hydrogen() { cd hydrogen-chains && python3 replay.py; }                                    # needs PySCF for the integrals
[ $# = 0 ] && set -- dots atoms magnets chains holstein squares wide range open entropy electrons bosons entropy_electrons electrons_wide ising gas hydrogen
for part in "$@"; do ( $part ) > replay/$part.log 2>&1; echo "$part done"; done
