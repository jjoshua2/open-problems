# pack.sh <118|120> <state.npz>: package, configurations, checks
cd /home/claude/pk; PY=/home/claude/venv/bin/python; V=/home/claude/ext/verifier; P=/home/claude/pk/pkg/$1; mkdir -p $P; cp $2 state_$1.npz
$PY entry/make.py state_$1.npz $P && cp entry/host_state.py entry/jax_host.py $P/ && $PY entry/test_entry.py state_$1.npz $P && $PY entry/configs.py state_$1.npz $P; cp entry/instance_$1.json $P/instance.json
cd $V; XLA_PYTHON_CLIENT_PREALLOCATE=false /home/claude/vver/bin/python op_verify.py logpsi-check --instance-file $P/instance.json --state python:$P/host_state.py:build --params $P/state.npz --configs $P/configs.npz > /home/claude/pk/r/lpcheck_$1.txt 2>&1; grep -E "pass|max_abs" /home/claude/pk/r/lpcheck_$1.txt || tail -5 /home/claude/pk/r/lpcheck_$1.txt; sha256sum $P/state.npz
