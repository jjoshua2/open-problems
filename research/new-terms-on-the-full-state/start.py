"""start.py STATE.npz H.npz OUT.npz [scale]: puts the best equal-spin terms of likeh.py into a state (h0, h2, g0, g2), fixed old numbers"""
import sys,json,numpy as np; sys.path[:0]=[__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../qmbl-heg2d-pair-motion/train')]
from vmc import *
s=dict(np.load(sys.argv[1],allow_pickle=True)); A=np.load(sys.argv[2]); sc=float(sys.argv[4]) if len(sys.argv)>4 else 1.
f,h,w=A['f'][:,:41],A['h'][:,:41],A['w']; w=w/w.sum(); E0=w@h[:,0]; h=h-E0*f; mu=w@f; mu[0]=0; f=f-mu; h=h-np.outer(h[:,0],mu); sd=np.sqrt(w@f**2); k=np.array([i for i in range(1,41) if (i-1)%10<8]); F=(w*h[:,0])@f[:,k]/sd[k]; H=((f[:,k]*w[:,None]).T@h[:,k]); H=(H+H.T)/2/np.outer(sd[k],sd[k])
c=np.zeros(41); c[k]=-np.linalg.solve(H+1e-2*np.median(np.diag(H))*np.eye(len(k)),F)/sd[k]*sc; print('rms change',np.sqrt(w@((f@c)**2)),np.round(c[1:].reshape(4,10)*1e3,2))
p={q[2:]:np.asarray(v,float) for q,v in s.items() if q.startswith('p_')}; keys=[str(q) for q in s['keys']]; p=unflat(s['avg'],p,keys); one=1-(mu@c)
for q,v in zip(('h0','h2','g0','g2'),c[1:].reshape(4,10)): p[q]=v
keys=sorted(keys+['h0','h2','g0','g2']); a=np.concatenate([np.ravel(p[q]) for q in keys])
np.savez(sys.argv[3],cfg=s['cfg'],x=s['x'],it=0,key=s['key'],prev=np.zeros(len(a)),mc=s['mc'],avg=a,keys=np.array(keys),**{'p_'+q:v for q,v in p.items()})
