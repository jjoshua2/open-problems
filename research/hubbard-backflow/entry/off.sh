# resumable official score with the warm-up fix: off.sh <pkg> <instance json> <seed> <tag> [extra args]
cd /home/claude/runs; P=$1; I=$2; S=$3; T=$4; shift 4
QMBL_CKPT=/home/claude/runs/offck_$T.pkl XLA_PYTHON_CLIENT_PREALLOCATE=false /home/claude/vver/bin/python score_resume.py /home/claude/ext/verifier score --instance-file $I --state python:$P/host_state.py:build --params $P/state.npz --seed $S --max-hours 8 --chunk-size 49152 --progress /home/claude/runs/prog_$T.txt --out sc_$T.json "$@" >> sc_$T.log 2>&1
echo "exit $?" >> sc_$T.log
