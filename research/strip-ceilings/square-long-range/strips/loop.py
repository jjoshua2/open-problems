from heff import *; import argparse
a=argparse.ArgumentParser(); a.add_argument('H',type=int); a.add_argument('D',type=int); a.add_argument('R',type=int); a.add_argument('r',type=int); a.add_argument('n',type=int); a.add_argument('out'); a.add_argument('--state'); a.add_argument('--x'); a.add_argument('--keep',type=float,default=1e-3); a.add_argument('--ops',type=int,default=80); a.add_argument('--sweeps',type=int,default=4); a.add_argument('--fit',type=int,default=5); a.add_argument('--th',type=int,default=1); a.add_argument('--dt',default='f8'); a.add_argument('--grow',default='32,64,128,256,512'); a=a.parse_args(); torch.set_num_threads(a.th); T0=time.time(); dt=torch.float64 if a.dt=='f8' else torch.float32
def embed(x,R0,r0,R,r):
    """couplings of a shorter range as a starting point"""
    n0=len(Coupling(R0,r0).keys); c=Coupling(R,r); n=len(c.keys); y=torch.zeros(2*n+2)
    for z in (0,1):
        for i,k in enumerate(Coupling(R0,r0).keys):
            if k in c.ix: y[z*n+c.ix[k]]=x[z*n0+i]
    y[-2:]=x[-2:]; return y
if a.x: x,R0,r0=pickle.load(open(a.x,'rb')); x=embed(x,R0,r0,a.R,a.r)
else: n=len(Coupling(a.R,a.r).keys); x=torch.zeros(2*n+2); x[0]=x[n]=.1; x[-2:]=.09
if a.state: S=pickle.load(open(a.state,'rb'))
else:
    H0=u1.neel_strings(a.H); H0+=[[0,[(0,'z')],-.5],[a.H-1,[(0,'z')],-.5]]; S=u1.optimise(a.H,H0,[(k,4) for k in map(int,a.grow.split(',')) if k<=a.D],log=lambda *q:0)
D=Dense(S,dt); J=Joined(D); best=0
for it in range(a.n):
    n=len(Coupling(a.R,a.r).keys)
    x,split=fit(J,a.R,a.r,x,it=a.fit if it else 12,max_eval=(a.fit if it else 12)+3,log=lambda *q,**k:0); e1=float(J.energy(*split(x))); t1=time.time()-T0
    if e1<best: best=e1; pickle.dump((S,x,a.R,a.r,e1),open(a.out,'wb'))
    sel,items,_=heff(J,*split(x),a.keep,a.ops); S=u1.optimise(a.H,sel,[(a.D,a.sweeps)],log=lambda *q:0,S=S); D=Dense(S,dt); J=Joined(D); e0=float(J.energy(*split(x)))
    print(it,'gates %.6f state %.6f'%(e1,e0),'couplings',len(sel),'D',sum(S.dims(a.H-1).values()),f't={time.time()-T0:.0f} (state {time.time()-T0-t1:.0f})',flush=True)
    if e0<best: best=e0; pickle.dump((S,x,a.R,a.r,e0),open(a.out,'wb'))
n=len(Coupling(a.R,a.r).keys); print({k:round(float(v),4) for k,v in zip(Coupling(a.R,a.r).keys,x[:n])},x[-2:].tolist())
