ulimit -v 4000000
while pgrep -f q1.sh >/dev/null; do sleep 1; done
python3 trial.py t2_onlyE0 1/2 6 'dict(spec=base(2)+E0())'
python3 trial.py t2_none 1/2 6 'dict(spec=base(2))'
python3 trial.py t2_E0far 1/2 6 'dict(spec=base(2)+E0(A,2))'
python3 trial.py t2_E0q 1/2 6 'dict(spec=base(2)+E0(2,2,2))'
python3 trial.py t2_E0t5 1/2 6 'dict(spec=base(2)+E0(2,5))'
