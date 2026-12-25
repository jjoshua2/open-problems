"""check of qg.py: two different strip states on six columns (12 spins each, random spin-singlet states of low entanglement), gates applied to the full 24-spin vector"""
import sys,time; from qg import *; from link2 import gateB,NB; torch.set_num_threads(4); torch.set_grad_enabled(False); g=.68; rng=torch.Generator().manual_seed(3)
def ap(v,M,q,N):
    k=len(q); t=v.reshape([2]*N); r=[i for i in range(N) if i not in q]; p=list(q)+r; t=t.permute(p).reshape(2**k,-1); t=(M@t).reshape([2]*N); inv=[p.index(i) for i in range(N)]; return t.permute(inv).reshape(-1)
def state():
    s=torch.tensor([0,1.,-1,0],dtype=T64)/2**.5; v=s
    for _ in range(5): v=torch.outer(v,s).reshape(-1)
    for c in range(5): v=ap(v,gateB(1.5*torch.randn(NB,dtype=T64,generator=rng)),[2*c,2*c+1,2*c+2,2*c+3],12)
    return v
a,b=state(),state(); dens=lambda v: torch.outer(v,v).reshape([2]*24).permute([k for i in range(12) for k in (i,12+i)]).reshape([16]*6)
# spins: column c (0..5), lower pair 4c, 4c+1, upper pair 4c+2, 4c+3; blocks: columns 1,2 and 3,4
N=24; v=torch.outer(a,b).reshape([2]*24).permute([k for c in range(6) for k in (2*c,2*c+1,12+2*c,12+2*c+1)]).reshape(-1)
pq=.06*torch.randn(NPT,dtype=T64,generator=rng); pg=.06*torch.randn(NPT,dtype=T64,generator=rng); Q,G=gate(rot(pq)),gate(rot(pg))
col=lambda c: [4*c+k for k in range(4)]; block=lambda c: [4*c,4*c+4,4*c+1,4*c+5,4*c+2,4*c+6,4*c+3,4*c+7]      # a b c d a' b' c' d' on columns c, c+1
for c in (0,2,4): v=ap(v,Q,col(c)+col(c+1),N)
# in-block energy needs only the gates on columns 0-3
for c in (1,3): v=ap(v,G,block(c),N)
def ss(i,j): w=ap(v,torch.tensor(dot(2,0,1)),[i,j],N); return float(v@w)
B1,B2=block(1),block(3); W=lambda w: g if w=='g' else 1.
low=sum(W(w)*ss(B1[i],B2[j]) for i,j,w in RIGHT); up=sum(W(w)*ss(B1[4+i],B2[4+j]) for i,j,w in RIGHT); inb=float(v@ap(v,g*H8['g']+H8['1'],B1,N))
print('vector: block %.8f, side lower %.8f, side upper %.8f'%(inb,low,up))
z=torch.zeros(256,256,dtype=T64)
import qg
for sg in (-1,):
    qg.CH=sg; E=Edge(dens(a),dens(b),[z,z],[z,z],1e-6,torch.float64); print('ranks',[len(q) for x in E.q for q in x]); t=time.time(); p=energy(E,pq,pg,parts=True); tot=float(p['1']+g*p['g']); print(sg,'contraction: all %.8f'%tot,'vector: all %.8f'%(inb+low+up),f'{time.time()-t:.1f}s')
S=reversal(); R=torch.tensor([int(format(i,'08b')[::-1],2) for i in range(256)]); print('reversal map',float((gate(rot(S@pg))-gate(rot(pg))[R][:,R]).abs().max()))

