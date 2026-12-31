"""How the 12x12 starting states were made, kept as a record: widen the 6x12 state of the stripes thread, then add the U rule. Needs widen.py from claude/project-thread-zi246i in /tmp/wide."""
import sys; sys.path.insert(0,'/tmp/wide')
import numpy as np, cbf, widen
R='/home/user/open-problems/research/hubbard-backflow/runs/'
s,d=cbf.load('/mnt/project-files/hubbard-order/f6_6x12_nel60.npz')
a,_=cbf.load(R+'l2_none.npz'); b,_=cbf.load(R+'U16.npz')
G=widen.widen(s,12,12); print('filling',widen.filling(G)*12/16)
sc=a.b[0]
for q in ('b','f0','fm','hop','kap','ja'): print(q, 's-a rms',np.sqrt(((getattr(s,q)-getattr(a,q))**2).mean()) if getattr(s,q).shape==getattr(a,q).shape else getattr(s,q).shape,'b-a',np.sqrt(((getattr(b,q)-getattr(a,q))**2).mean()))
def J(st):  # pair factors by displacement
    g=st.geo.lat; o={}
    return {q:{(min(x,g.lx-x),min(y,g.ly-y)):getattr(st,q)[0,x*g.ly+y] for x in range(g.lx) for y in range(g.ly)} for q in 'wuv'}
Ja,Jb=J(a),J(b); l=G.geo.lat; L=G.geo.L
ax=np.minimum((l.x[None]-l.x[:,None])%12,(l.x[:,None]-l.x[None])%12); ay=np.minimum((l.y[None]-l.y[:,None])%12,(l.y[:,None]-l.y[None])%12)
def dJ(q):
    k=max(Ja[q]); f=lambda x,y:Jb[q][min(x,3),min(y,8)]-Ja[q][min(x,3),min(y,8)]; c=f(3,8) if q!='v' else 0
    return np.vectorize(lambda x,y:f(x,y)-c)(ax,ay)
D={q:dJ(q) for q in 'wuv'}
for U in (6,8,10,15):
    w=(U-8)/8; k={q:getattr(G,q)+w*(getattr(b,q)-getattr(a,q)) for q in ('f0','fm','hop','kap','ja')}
    for q in 'wuv': k[q]=getattr(G,q)+w*D[q]
    # outer hopping by displacement
    da=dict(zip(__import__('pbf').disp(6,16,4),b.b/b.b[0]*a.b[0]-a.b)); bb=G.b.copy()
    for i,(x,y) in enumerate(__import__('pbf').disp(12,12,4)):
        x2=x-12*(x>6); y2=y-12*(y>6)
        if abs(x2)<=3: bb[i]+=w*da.get((x2%6,y2%16),0)*(.5 if abs(x2)==3 else 1)
    cbf.State(G.geo,G.N,G.Phi,bb,U=U,**k).save(R+f'w12_U{U}.npz',it=0)
