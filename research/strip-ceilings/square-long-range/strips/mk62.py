from e2 import *
S,x,R,r,e=pickle.load(open(sys.argv[1],'rb')); n=len(Coupling(R,r).keys); _,cp0,gs,lay=pickle.load(open(sys.argv[2],'rb')); cps={}
for i,k in enumerate('tb'):
    v=x[i*n:(i+1)*n].clone(); c=Coupling(R,r); v[c.ix[0,0,0]]=cp0[k].v[cp0[k].ix[0,0,0]]; cps[k]=Coupling(R,r,v)
pickle.dump((S,cps,gs,lay),open(sys.argv[3],'wb')); print(e,{k:round(float(a),3) for k,a in zip(cps['t'].keys,cps['t'].v)})
