from e2 import *; torch.set_num_threads(2)
S=pickle.load(open('H4a_s.pkl','rb')); D=Dense(S); J=Joined(D); x,R,r=pickle.load(open('H4a_x.pkl','rb')); n=len(Coupling(R,r).keys); cps={'t':Coupling(R,r,x[:n]),'b':Coupling(R,r,x[n:2*n])}
ref=J.energy(cps,{'t':x[2*n],'b':x[2*n+1]},detail=True); print('reference',float(ref[0]),{k:round(float(v),6) for k,v in ref[1].items()})
nm=[''.join(s) for s in itertools.product('IXJZ',repeat=4) if s.count('J')%2==1 and (s.count('J')+s.count('X'))%2==0]
v=torch.zeros(len(nm)); v[nm.index('JIXI')]=-float(x[2*n]); v[nm.index('IJIX')]=-float(x[2*n]); z=torch.zeros(len(nm))
for lay in (1,2):
    t=time.time(); F=Full(D,cps,lay); t1=time.time()-t; p={}; e=F.energy({k:[v,z][:lay] for k in 'tb'},p); print('layers',lay,'rung gates only %.9f'%float(e),p['t'],f'{t1:.1f}s',len(F.seams['t'].calls),'imag',max(float(q.imag.abs().max()) for q in F.rho['t'][1][0][2:]),flush=True)
