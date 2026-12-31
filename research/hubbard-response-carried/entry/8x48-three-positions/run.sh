# the full pair, not started yet: about 18 hours a sampler on 4 cores; the same command continues it after a stop. Run from a frozen checkout of research-index.
# usage: bash run.sh /path/to/frozen/index RUNDIR
H=$(cd "$(dirname "$0")" && pwd)
python "$1/verify.py" pair --instance-file "$H/instance.json" --state "python:$H/host_state.py:build" --params "$H/state.npz" --chunk-size 49152 --host-chunk 49152 --max-hours 30 --dir "$2"
