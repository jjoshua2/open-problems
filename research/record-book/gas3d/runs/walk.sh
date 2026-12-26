# The runs behind walk.csv, about 25 minutes on 4 cores. Build ../walk first (the command is in walk.cpp), then, in this folder: sh walk.sh
# Every cell is run with a time step and with twice that step. 27 electrons at rs 50 drown in noise at the longer step, so that run is left out of walk.csv.
fit() { ../walk fit $1 $2 $3 p_$1_$2_$3.txt 60 $(python3 -c "print(.06 / (3 * $3) ** .5)") .006; }
run() { ../walk exact $1 $2 $3 p_$1_$2_$3.txt $4 $5 $6 24 .5 1 60 h_$1_$2_$3$7.bin; }       # minutes, step, steps between two times
fit 7 0 100;  run 7 0 100 .7 .003 8;    run 7 0 100 .7 .006 4 _double
fit 7 0 50;   run 7 0 50 1 .004 6;      run 7 0 50 .7 .008 3 _double
fit 7 7 100;  run 7 7 100 1.5 .003 7;   run 7 7 100 1.2 .006 4 _double
fit 7 7 50;   run 7 7 50 2 .004 5;      run 7 7 50 1.2 .008 3 _double
fit 19 0 100; run 19 0 100 1.5 .003 7;  run 19 0 100 1.2 .006 4 _double
fit 19 0 50;  run 19 0 50 1.5 .004 5;   run 19 0 50 1.2 .008 3 _double
fit 27 0 100; run 27 0 100 2 .003 6;    run 27 0 100 1.4 .006 3 _double
fit 27 0 50;  run 27 0 50 2 .004 4
python3 -W ignore ../walk_fit.py --csv h_*.bin > walk.csv
