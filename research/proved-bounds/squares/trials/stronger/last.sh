while [ $(ps aux | grep -c "[r]unq.sh q1[34]") -gt 0 ]; do sleep 1; done
L=8 bash runq.sh q15
bash runq.sh q16 > runs/q16.out 2>&1; ulimit -v 4000000
sed 's/q1=has(SQ, L4, T4, Z4), q0=has(SQ, L4, T4, Z4)/q1=has(SQ, L4)/' check_new.py > check_new2.py
timeout 1200 python3 check_new2.py square 1/2 > runs/check.out 2>&1
python3 base8.py > runs/base8.out 2>&1
