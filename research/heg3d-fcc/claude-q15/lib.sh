cd /home/claude/q15; export OPENBLAS_NUM_THREADS=1; PY=/home/claude/vver/bin/python
r(){ [ -f runs/$1.done ] || { $PY opt.py runs/$1.npz "${@:2}" >> runs/$1.log 2>&1 && touch runs/$1.done; }; }        # r NAME NU:ND RS INIT ITER W TAU NL EPS
s(){ [ -f runs/$1.sdone ] || { $PY samp.py runs/s_$1 runs/$1.npz "${@:2}" >> runs/s_$1.log 2>&1 && touch runs/$1.sdone; }; }   # s NAME NU:ND RS SEED W BLOCKS NL EPS
v(){ [ -f runs/v_$1.json ] || $PY vscore.py runs/v_$1.json runs/$2.npz "${@:3}" >> runs/v_$1.log 2>&1; }              # v TAG NAME NU:ND RS SEED first|second BUDGET PATHS
