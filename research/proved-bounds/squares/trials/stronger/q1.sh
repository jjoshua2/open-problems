ulimit -v 4000000
python3 trial.py t2_warm 1/2 6 'dict(triples=2)' 'dict(warm="t2",plan=((1e-3,200),),polish=300)'
python3 trial.py t2_gsall 1/2 6 'dict(triples=2,gspairs="all")'
python3 trial.py t2_stat 1/2 6 'dict(triples=2,odd=18,fives=8)'
python3 trial.py t2_spin 1/2 6 'dict(triples=2,spin3=2,t7far=1)'
python3 trial.py t2_gs3 1/2 6 'dict(triples=2,gs7=2)'
python3 trial.py t2_gs33 1/2 6 'dict(triples=2,gs7=2,gs3=2)'
