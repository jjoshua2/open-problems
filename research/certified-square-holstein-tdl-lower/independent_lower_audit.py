"""Independent exact all-phonon Holstein lower and free kinetic audit."""
from fractions import Fraction as F
from itertools import product
from math import lcm
from collections import Counter
from pathlib import Path
import gzip,json
from independent_upper_audit import V,sincos,sinc,pi,T,check
P=Path(__file__).resolve().parent

def geometry():
    edges={(0,1),(0,2),(1,3),(2,3)}
    for L in [4,6,8]:
        bonds=Counter();sites=Counter()
        for x,y in product(range(L),repeat=2):
            ss=[((x+i)%L,(y+j)%L) for i,j in product(range(2),repeat=2)]
            check(len(set(ss))==4,"plaquette aliases")
            sites.update(ss)
            for i,j in edges:bonds[tuple(sorted((ss[i],ss[j])))]+=1
        expected={tuple(sorted(((x,y),((x+dx)%L,(y+dy)%L)))):2 for x,y in product(range(L),repeat=2)for dx,dy in [(1,0),(0,1)]}
        check(bonds==expected and len(bonds)==2*L*L and set(sites.values())=={4},"coverage")
    return edges

def nbrs(up,dn,edges):
    basis=list(product([a for a in range(16)if a.bit_count()==up],[a for a in range(16)if a.bit_count()==dn]))
    index={s:i for i,s in enumerate(basis)}
    ns=[];oc=[]
    for a,b in basis:
        nn={}
        for s in range(2):
            z=[a,b][s]
            for i,j in edges:
                if bool(z&(1<<i))==bool(z&(1<<j)):continue
                p=[a,b];p[s]=z^(1<<i)^(1<<j)
                sign=(-1)**sum(bool(z&(1<<k))for k in range(i+1,j))
                ix=index[tuple(p)]
                check(ix not in nn,"two terms to same hopping neighbor")
                nn[ix]=sign
        ns.append(nn)
        oc.append(tuple(((a>>i)&1)+((b>>i)&1)for i in range(4)))
    for i,nn in enumerate(ns):
        for j,sgn in nn.items():check(ns[j][i]==sgn,"CAR Hermitian")
    return ns,oc

def plaquette():
    edges=geometry()
    data=json.loads((P/'plaquette_1_2.json').read_text())
    M=data['M'];g=F(data['g']);a=F(data['a']);n=F(data['n']);tc=2*(1-a);c=2*g
    check((M,g,a,n)==(4,1,F(3,5),F(1,2)),"parameters")
    expected={(i,j)for i in range(1,5)for j in range(i+1)if i+j<=4}
    check({(r['nup'],r['ndn'])for r in data['sectors']}==expected and len(data['sectors'])==len(expected),"sector census")
    coords=list(product(range(M+1),repeat=4));index={v:i for i,v in enumerate(coords)}
    vals=[F(0)]+[None]*8;count=0
    for row in data['sectors']:
        up,dn=row['nup'],row['ndn'];cut=F(row['cut']);D=lcm(cut.denominator,g.denominator,tc.denominator,(g*c).denominator,(g/c).denominator)
        nn,oc=nbrs(up,dn,edges)
        q=json.loads(gzip.decompress((P/row['file']).read_bytes()))
        check(len(q)==len(nn) and all(len(w)==len(coords)and all(type(v)==int and v>0 for v in w)for w in q),"positive integer witness")
        m=None;rows=0
        for e,(neighbors,o) in enumerate(zip(nn,oc)):
            for p in coords:
                i=index[p];w=q[e][i];r=-int(cut*D)*w-int(tc*D)*sum(q[j][i] for j in neighbors)
                for j,k in enumerate(p):
                    z=k*D*w
                    if k<M:
                        u=list(p);u[j]+=1;z-=int(g*D)*o[j]*q[e][index[tuple(u)]]
                    else:z-=int(g*c*D)*o[j]*w
                    if k:
                        d=list(p);d[j]-=1;z-=int(g*D)*o[j]*k*q[e][index[tuple(d)]]
                    if k==M:
                        check(1-g*o[j]/c>=0,"tail monotonicity")
                        tail=((M+1)*D-int(g*c*D)*o[j]-int(g/c*D)*o[j]*(M+1))*w
                        z=min(z,tail)
                    r+=z
                check(r>=0,"negative exact row residual")
                if m is None or r*m[1]<m[0]*D*w:m=(r,D*w)
                rows+=1
        count+=rows;v=vals[up+dn];vals[up+dn]=cut if v is None else min(cut,v)
        print(f"plaquette {up},{dn} rows={rows} min={F(*m)} decimal={float(F(*m))} cut={cut}",flush=True)
    for N in range(5,9):vals[N]=vals[8-N]+4*g*g*(4-N)
    check(vals==[F(v) for v in data['values']],"particle-hole energies")
    candidates=[((vals[i]*(j-4*n)+vals[j]*(4*n-i))/(j-i)/4,i,j) for i in range(9)for j in range(i+1,9)if i<=4*n<=j]
    hull=min(candidates)
    check(hull[0]==F(data['local_hull']),"hull")
    print(f"local hull {hull} rows={count}",flush=True)
    return hull[0],a

def kinetic():
    M=256;mu=F(-1439,1000);n=F(1,2)
    edges=[sincos(2*i-M,M)[0] for i in range(M+1)]
    lo=[min(x.a,y.a) for x,y in zip(edges,edges[1:])]
    hi=[max(x.b,y.b) for x,y in zip(edges,edges[1:])]
    # On each cell cos is monotone (0 is a cell boundary); exact cell-average cos.
    av=[sincos(2*i+1-M,M)[0]*sinc(1,M)for i in range(M)]
    val=F(0);full=0;cross=0;empty=0
    for x,y in product(range(M),repeat=2):
        mn=-2*F(hi[x]+hi[y],T)-mu;mx=-2*F(lo[x]+lo[y],T)-mu
        if mn>=0:empty+=1
        elif mx<=0:
            val+=-2*F(av[x].b+av[y].b,T)-mu;full+=1
        else:
            val+=mn;cross+=1
    e=2*val/(M*M)+mu*n
    K=F(e.numerator*10**8//e.denominator,10**8)
    pilo=F(pi.a,T)
    h=-16/pilo**2
    Kh=F(h.numerator*10**8//h.denominator,10**8)
    print(f"free quarter full={full} cross={cross} empty={empty} e={e} K={K}; half analytic={Kh}",flush=True)
    return K,Kh
if __name__=='__main__':
    local,a=plaquette();K,Kh=kinetic();E=local+a*K
    check(E==F("-2.050035932"),"quarter final")
    # Only after separate U2 universal anchor replay, use these addressed fixed rational values.
    anchor=F("-1.3557139")-1
    U=F(98,100);g2=U/2
    H=(1-U/2)*Kh+U/2*anchor-g2
    check(H==F("-2.4710806704"),"half final")
    print(f"final exact quarter={E}, half conditional on U2 replay={H}",flush=True)
