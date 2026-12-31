"""start file from toy gates and an earlier strip"""
from e2 import *
toy,state,xf,out=sys.argv[1:5]; g=pickle.load(open(toy,'rb')); S=pickle.load(open(state,'rb')); x,R,r=pickle.load(open(xf,'rb')); n=len(Coupling(R,r).keys); cps={'t':Coupling(R,r,x[:n]),'b':Coupling(R,r,x[n:2*n])}; J=g.pop('J')
for e in 'tb':      # the rung coupling moves into the gates partly, as in the toy
    v=cps[e].v.clone(); v[cps[e].ix[0,0,0]]=J[0,0,0]; cps[e]=Coupling(R,r,v)
gs={e:[g[k] for k in sorted(g)] for e in 'tb'}; pickle.dump((S,cps,gs,len(g)),open(out,'wb'))
