set -euo pipefail
sha256sum -c PRELOCK.sha256
sha256sum -c INPUT.sha256
./ci transform | tee transform.log
python solve.py transfer | tee solve.log
sha256sum transfer-native.bin transfer-q.txt transfer-v0.bin transfer-solve-receipt.json transfer-ptr.bin transfer-ind.bin transfer-val.bin > CANDIDATE.sha256
sha256sum -c CANDIDATE.sha256
./ci score | tee score.log
python exact_round.py | tee exact.log
