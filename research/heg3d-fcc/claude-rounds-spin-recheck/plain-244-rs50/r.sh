cd /home/claude/rr613; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 OMP_WAIT_POLICY=passive SJB=/home/claude/q15/libsjb_lu.so ROUNDS=/home/claude/rr613/eng RQ=/home/claude/rr613/q LASTPOS=/home/claude/rr613/last
/home/claude/vver/bin/python $1 fcc_244_P_183_61_50 >> runs/$1.log 2>&1
