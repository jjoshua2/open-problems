"""spinpart.py STATE SAMPLES LIB: how much of what the library explains is the wrong total spin: S2(x) = S^2 psi / psi as one more function"""
import sys,json,numpy as np; sys.path[:0]=[__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../qmbl-heg2d-pair-motion/train')]
from vmc import *; from engine import Engine,SpinZero
s=dict(np.load(sys.argv[1],allow_pickle=True)); c=make_cfg(**json.loads(str(s['cfg']))); p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']])
A=np.load(sys.argv[3]); f,e,w,nm,n=A['f'],A['e'],A['w'],A['names'],int(A['n']); N=len(e); x=np.load(sys.argv[2])['x'][:N]; E=Engine(c,p,'double'); Z=SpinZero(E,1/6)
l,sg=E.run(p,x,0)[:2]; l0,s0=Z.run(p,x)[:2]; r=sg*s0*np.exp(l0-l); np.save(sys.argv[3][:-4]+'_r.npy',r)
u=1e6/n; w=w/w.sum(); print('psi0 below psi',((w@(e*r))/(w@r)-w@e)*u,'<r>',w@r)
kind=np.array([v.split()[0]+(' '+v.split()[1] if v[:3]=='pHp' else '') for v in nm]); G=np.array_split(np.random.default_rng(0).permutation(N),8)
def share(f,w,e,tag):
    w=w/w.sum(); e=(e-w@e)*u; f=f-w@f; f=f/np.sqrt(w@f**2); print(tag,'rms %.1f'%np.sqrt(w@e**2),end='  ')
    for nme,k in list({q:np.where(kind==q)[0] for q in ('pp','pHp ij','pHp ii','local')}.items())+[('ALL',np.arange(len(nm)))]+([('S2',[len(nm)]),('S2+ALL',np.arange(len(nm)+1))] if f.shape[1]>len(nm) else []):
        k=np.array(k); sse=0
        for g in G:
            t=np.setdiff1d(np.arange(N),g); S=(f[t][:,k]*w[t,None]).T@f[t][:,k]; S+=1e-3*np.trace(S)/len(k)*np.eye(len(k)); b=np.linalg.solve(S,f[t][:,k].T@(w[t]*e[t])); sse+=w[g]@(e[g]-f[g][:,k]@b)**2
        print(f'{nme} {1-sse/(w@e**2):.4f}',end='  ')
    print()
share(f,w,e,'as before'); share(np.c_[f,r],w,e,'with S2')
