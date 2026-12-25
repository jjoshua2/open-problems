source /home/user/v/bin/activate; export VERIFIER=/home/user/r58/ver PYTHONPATH=/home/user/r58/ver VERIFIER_PYTHON=/home/user/vv/bin/python; cd /home/user/pm6/train; W=/home/user/pw
# r N RS SOURCE ITERS SR UNTIL TAG
r(){ python cell.py $1 $(($1/2)) $2 $3 $W/c/$1_$2$7 $W/i$1_$2.json --law 1 --iters $4 --sr $5 --until ${6:-score} >> $W/c/$1_$2$7/cell_${6:-score}.log 2>&1; }
