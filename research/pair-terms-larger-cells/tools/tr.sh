# tr.sh FOLDER/NAME INIT ITERS RS N NUP [vmc options]   restarts itself from the checkpoint
source /home/user/v/bin/activate; export VERIFIER=/home/user/r58/ver PYTHONPATH=/home/user/r58/ver; cd /home/user/pm4/train
o=/home/user/pw/$1; i=/home/user/pw/$2; n=$3; r=$4; N=$5; u=$6; shift 6
python -u vmc.py $o --cfg "{\"layers\":3,\"K\":10,\"npw\":6,\"rs\":$r,\"nup\":$u,\"ndn\":$((N-u))}" --init $i --iters $n --useavg 0 --tmax 1e9 --mu .9 --lam0 .1 --burn 60 --mc $(python -c "print(2.2*(26/$N)**.89)") "$@" >> $o.log 2>&1
