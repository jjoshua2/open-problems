# resumable official score with the warm-up fix: off.sh <pkg dir> <seed> <tag> [--second]
cd /home/claude/pk/r; P=$1; S=$2; T=$3; shift 3
QMBL_CKPT=/home/claude/pk/r/offck_$T.pkl XLA_PYTHON_CLIENT_PREALLOCATE=false /home/claude/vver/bin/python ../score_resume.py /home/claude/ext/verifier score --instance-file $P/instance.json --state python:$P/host_state.py:build --params $P/state.npz --seed $S --max-hours 8 --chunk-size 49152 --progress /home/claude/pk/r/prog_$T.txt --out sc_$T.json "$@" >> sc_$T.log 2>&1
echo "exit $?" >> sc_$T.log
