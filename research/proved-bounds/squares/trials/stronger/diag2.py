import build,sys,pickle,numpy as np
d=pickle.load(open("runs/%s.pkl"%sys.argv[1],"rb"))
P=build.custom(6,"1/2",[(0,[(0,0),(1,99)]),(0,[(3,0),(4,99)])],log=lambda *a,**k:None)
val={int(k):v for k,v in zip(d["keys"],d["y"]) if k}; val[0]=1.0
y=np.array([val.get(int(k),np.nan) for k in P.keys]); print("missing",np.isnan(y).sum(),"energy",P.c@y)
F=build.Forms(P)
t,r,n=build.spin_zero_rows(P,0); M,g=F.matrix(t,r); v=M@y; print("S_tot^2/N*4",v[0],"largest <Stot.Sa Dbc>",abs(v[g]).max())
E=P.c@y; t,r,n=build.energy_rows(P,0,E=E); M,g=F.matrix(t,r); v=M@y*36
print("N(<hX>-e<X>)",[(n[i],round(v[i],4)) for i in g])
# variance of H
J={a[:2]:0 for a in []}
w=np.zeros(r)
import relax
for a,b,j in P.int_bonds:
    q=min(relax.canonical(4,gg[[a,b]])[0] for gg in P.lat.group); w[n.index((4,q))]+=0.25*j/P.unit
print("variance of H",w@v,"(N e)^2",(36*E)**2)
