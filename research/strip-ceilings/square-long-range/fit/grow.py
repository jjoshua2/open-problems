import sys,pickle,time; from e2 import *
S,cps,gs,lay=pickle.load(open(sys.argv[1],'rb')); t=time.time()
for m in [int(x) for x in sys.argv[3:]]:
    S.expand(m)
    for k in range(5): S.sweep(); 
    print(m,sum(S.dims(5).values()),S.energy(),S.energy()/6,f'{time.time()-t:.0f}s',flush=True)
    pickle.dump((S,cps,gs,lay),open(f'{sys.argv[2]}{m}.pkl','wb'))
