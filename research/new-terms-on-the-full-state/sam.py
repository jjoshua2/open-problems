"""sam.py STATE.npz OUT.npz N ROUNDS: samples of psi^2 (1 + b grad^2), weighted back"""
import sys,json,numpy as np; sys.path[:0]=[__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../qmbl-heg2d-pair-motion/train')]
from vmc import *; from engine import Engine
s=dict(np.load(sys.argv[1],allow_pickle=True)); c=make_cfg(**json.loads(str(s['cfg']))); p={k[2:]:np.asarray(v,float) for k,v in s.items() if k.startswith('p_')}; p=unflat(s['avg'],p,[str(k) for k in s['keys']])
E=Engine(c,p,'double'); cap=25*(5/c.rs)**1.55; mc=float(s['mc']); x=np.asarray(s['x'],float)[:int(sys.argv[3])]; X=[];W=[]
x,_=E.sample(p,x,mc,60,cap,5); b=1/np.median((E.run(p,x,1)[2]**2).sum(1)); x,_=E.sample(p,x,mc,60,cap,6,b)
for r in range(int(sys.argv[4])):
    x,a=E.sample(p,x,mc,15,cap,100+r,b); W.append(1/(1+b*(E.run(p,x,1)[2]**2).sum(1))); X.append(x)
print('acceptance',a); np.savez(sys.argv[2],x=np.concatenate(X),w=np.concatenate(W))
