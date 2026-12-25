#!/usr/bin/env python3
"""Independent exact replay. No scipy, numpy, or import of generator.
Uses fixed-point outward interval LDL on unrounded rational nodal matrix,
not the primary integer determinant recursion, and integrates shell potential
directly by splitting the angular integral."""
from fractions import Fraction as R
from pathlib import Path
from math import floor,ceil
import json,hashlib,sys,csv
D=1<<100
HERE=Path(__file__).resolve().parent
COMMIT='8f93cdc52874c5da118c520485f6ce9b5d2eda16'
def require(c,m):
    if not c:raise ValueError(m)
def flo(x):return R(floor(x*D),D)
def cei(x):return R(ceil(x*D),D)
def sphere(x,beta,t):
    if not x:return 1/t
    # radius s of electron shell points has density s/(2 beta x²)
    A=x*abs(1-beta);B=x*(1+beta)
    k=min(B,max(A,t))
    # integral_A^B s/max(s,t) ds
    return ((k*k-A*A)/(2*t)+B-k)/(2*beta*x*x)
def potential(x,b,q,a,ze):return sum(c*sphere(x,a,d) for c,d in zip(q,b))/ze
def mesh(v,Rmax,ratio):
    x=R(1,200);out=[R(0),x]
    while x<Rmax:
       h=min(R(1,2),x*(ratio-1));y=min(Rmax,R((x+h).numerator*10000000//(x+h).denominator,10000000))
       require(y>x,'degenerate grid')
       out.append(y);x=y
    return out
def cpot_min(t,u,l):
    # evaluate both endpoints and possible stationary point, independently.
    k=l*(l+1)
    vals=[R(k,2)/s**2-1/s for s in (t,u)]
    if k and t<=k<=u:vals.append(-R(1,2*k))
    return min(vals)
def tail_min(Rmax,alpha,bs,qs,ze,l):
    require(Rmax*abs(alpha-1)>=max(bs),'tail support')
    g=1-sum(qs)/(max(R(1),alpha)*ze)
    c=l*(l+1)
    cand=[R(0),R(c,2)/Rmax**2-g/Rmax]
    if g>0 and c>=g*Rmax and c!=0:cand.append(-g*g/(2*c))
    return min(cand)
def count_interval(di,off):
    # true LDL pivot enclosed with outward interval arithmetic.
    a,b=flo(di[0]),cei(di[0])
    require(a>0 or b<0,'first pivot interval touches 0')
    neg=int(b<0)
    for d,o in zip(di[1:],off):
        o2=o*o; a,b=flo(d-o2/a),cei(d-o2/b)
        require(a>0 or b<0,'pivot interval touches 0')
        neg+=b<0
    return neg
def radial_index(l,lam,x,V):
    require(lam<=0,'first interval uses -lambda nonnegative')
    # independently assemble via elemental T and L2 Gram matrices.
    n=len(x)-1;d=[R(0)]*n;off=[]
    h=x[1]
    require(0<h<R(1,2),'singular element coercivity')
    # u(r)=u(h)r/h + w(r), w(0)=w(h)=0.
    # integral w²/r <= h||w'||², |int u(h)w/h| <= |u(h)|sqrt(h)||w'||/3.
    # Thus Schur lower correction to u(h)² is -(sqrt(h)/3)²/(1/2-h).
    d[0]=(1-h)/(2*h) - R(h,9)/(R(1,2)-h)
    for i in range(1,n):
        a,b=x[i],x[i+1];h=b-a
        p=cpot_min(a,b,l)+V[i+1]-lam
        k=R(9,2)/h**2+p
        require(k>0,'element residual coercivity')
        c=R(9,2)/h**2*p/k # same Schur scalar via factorized expression
        # gradient matrix [[1,-1],[-1,1]]/(2h) + c mass h/6[[2,1],[1,2]].
        d[i-1]+=1/(2*h)+c*h/3;d[i]+=1/(2*h)+c*h/3;off.append(-1/(2*h)+c*h/6)
    # no rounding of matrix at all, independently interval-bound pivots.
    return count_interval(d,off)
def verify(cert,source_ids=()):
    z,N,s=cert['Z'],cert['N'],cert['spin']
    require(isinstance(z,int) and isinstance(N,int) and z>0 and N>0 and 0<=s<=N and (N+s)%2==0,'spin sector')
    a,ze=R(cert['alpha']),R(cert['Zeff']); bs=list(map(R,cert['b_scaled']));qs=list(map(R,cert['q']))
    require(a>0 and a!=1 and ze==z+1/(2*a) and len(bs)==len(qs)>0 and all(b>0 and q>=0 for b,q in zip(bs,qs)),'shell parameters')
    Rmax,ratio=R(cert['R']),R(cert['ratio']);require(Rmax>=R(1,200) and ratio>1,'mesh')
    x=mesh(None,Rmax,ratio);require(len(x)==cert['nodes'],'mesh length')
    vs=[potential(xx,bs,qs,a,ze) for xx in x]
    require(all(v>=w>=0 for v,w in zip(vs,vs[1:])),'monotonic potential')
    tail=tail_min(Rmax,a,bs,qs,ze,0);require(tail==R(cert['tail_lower']),'tail floor mismatch')
    L=cert['maxl'];require(L==4 and x[1]<=L*(L+1)/2,'supported angular cutoff / first interval')
    high=min([R(0),tail_min(Rmax,a,bs,qs,ze,L)]+[cpot_min(a,b,L)+p for a,b,p in zip(x[1:-1],x[2:],vs[2:])])
    require(high==R(cert['high_lower']),'high angular floor')
    ls=cert['levels'];require(sorted((l,j) for l,j,*_ in ls)==[(l,j) for l in range(L) for j in range(5-l)],'level coverage')
    floors=[];tailset=[high];ncheck=0
    for l,j,ss,prev,istail in ls:
        e=R(ss);bare=-R(1,2*(l+j+1)**2)
        require(e>=bare,'level weaker than hydrogen')
        if e>bare:
            require(e<=tail and e<=0,'invalid spectral endpoint')
            count=radial_index(l,e,x,vs);require(count<=j,('radial index',l,j,e,count))
            ncheck+=1
        require(istail==(j==4-l),'tail level flag')
        if istail:tailset.append(e)
        else:floors.extend([e]*(2*l+1))
    # calculate reference energy by explicit self and pair terms; exact.
    C=(sum(q*q/(2*b) for q,b in zip(qs,bs))+sum(qs[i]*qs[j]/max(bs[i],bs[j]) for i in range(len(qs)) for j in range(i)))/ze
    require(C==R(cert['reference_scaled']),'reference shell energy')
    floors=sorted(floors+[min(tailset)]*N)
    up=(N+s)//2;dn=N-up
    E=ze**2*(sum(floors[:up])+sum(floors[:dn])-C)
    require(E==R(cert['lower_total']),'final floor')
    hashes=json.load(open(HERE/'source_hashes.json'))
    for id in source_ids:
       data=(HERE/'official'/(id+'.json')).read_bytes()
       sha=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
       require(hashes[id]['match'] and sha==hashes[id]['sha'],'official Git blob mismatch')
       row=json.loads(data);p=row['params']
       require(row['model']=='Atom' and row['lattice']=='atom' and row['boundary']=='O' and row['n_electrons']==N and p['Z']==z and p['N_up']==up and p['N_dn']==dn and p['charge']==z-N and p['basis']=='none' and not any(p.get(k) for k in ('variant','frozen_core','pseudopotential')),'atomic instance mismatch')
    return dict(Z=z,N=N,spin=s,lower_total=str(E),radial_checks=ncheck,nodes=len(x),official=source_ids)
if __name__=='__main__':
    paths=[Path(x) for x in sys.argv[1:]] or sorted((HERE/'certs').glob('cert_*.json'))
    results=[]
    for p in paths:
        c=json.load(open(p));refs=[r['id'] for r in c.get('references',[]) if r['id'].startswith('Atom/')]
        if not refs and p.name=='certificate_18.json':refs=['Atom/Ar_q0_s0_none']
        if not refs and p.name=='certificate_30.json':refs=['Atom/Zn_q0_s0_none']
        r=verify(c,refs);results.append(r);print('PASS',p,r,flush=True)
    print('TOTAL verified',len(results),sum(r['radial_checks'] for r in results),'exact pivot replays',flush=True)
