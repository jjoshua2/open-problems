export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
cd /home/claude/pairs; D=/home/claude/pk/pkg/118s
/home/claude/rv/bin/python -u /home/claude/idx-pair118s/verify.py pair --instance-file $D/instance.json --state python:$D/host_state.py:build --params $D/state.npz --configs $D/configs.npz --chunk-size 49152 --max-hours 24 --dir /home/claude/pairs/p118s >> run118s.log 2>&1
echo "exit $?" >> run118s.log
