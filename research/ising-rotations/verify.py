"""Exact local amplitude contraction. No external packages required."""
import csv, json, sys
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from source import graph, inputs, check

def phase(n):
    # cos(angle), sin(angle), common denominator, tan(angle/2)=n/10000
    return 10000**2-n*n, 20000*n, 10000**2+n*n

def times(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])

def phase_power(c,s,d,j,k):
    """(cos(jp),sin(jp))*d**k where (cos p,sin p)=(c,s)/d."""
    v=d**(k-abs(j)),0
    for _ in range(abs(j)):
        v=times(v,(c,s if j>=0 else -s))
    return v

def half_A(t,near,outer,h,p,q):
    """h<X_a> + sum_b <Z_a Z_b>. Root is even. See RESULT.md."""
    cp,sp,dp=p
    cq,sq,dq=q
    ct,st,dt=phase(t)
    signs=[]
    for angle,mask in outer:
        _,sn,dn=phase(angle)
        signs.append([(-1,dn-sn),(1,dn+sn)])
    D=2*dt*h.denominator*prod(2*phase(x)[2] for x,_ in outer)
    tables=[]
    for b,angle in enumerate(near):
        c,s,d=phase(angle)
        deg=1+sum(b in mask for _,mask in outer)
        den=d*dp**deg
        D*=den*dq
        tab={}
        for z in (-1,0,1):
            mass=den if z else cp*(den//dp)
            for j in range(1-deg,deg):
                moment=times((c,s),phase_power(cp,sp,dp,j+z,deg))[1]
                tab[z,j]=((mass*cq,moment*sq),(mass*sq,-moment*cq))
        tables.append(tab)
    total=der=0
    for config in product(*signs):
        weight=prod(u for _,u in config)
        offset=[0]*len(near)
        for (a,_),(_,mask) in zip(config,outer):
            for b in mask:
                offset[b]+=a
        for z,w in [(-1,dt-st),(0,2*ct),(1,dt+st)]:
            g,f=(h.denominator,0),(h.numerator,0)
            for tab,j in zip(tables,offset):
                a,b=tab[z,j]
                r,i=times(f,a)
                x,y=times(g,b)
                f=(r+x,i+y)
                g=times(g,a)
            total+=weight*w*(-z*f[1] if z else f[0])
            der+=weight*w*(-z*g[1] if z else g[0])
    return F(total,D),F(der,D)

def half_B(t,near,outer,p,q):
    """<X_b>. Root is odd. A ternary variable denotes unchanged, or flipped with bra ±."""
    cp,sp,dp=p
    cq,sq,dq=q
    ct,st,dt=phase(t)
    D=dt
    factors=[]
    for angle in near:
        c,s,d=phase(angle)
        D*=2*d*dq*dp
        weights={0:((2*cq*d*cp,2*cq*s*sp),(2*cq*d*dp,0))}
        for sign in (-1,1):
            w=-sign*sq*c
            weights[sign]=((w*dp,0),(w*cp,w*sign*sp))
        factors.append(weights)
    for _,mask in outer:
        D*=dp**len(mask)
    total=0
    for z in product((-1,0,1),repeat=len(near)):
        u,v=(ct,st),(dt,0)
        for a,weights in zip(z,factors):
            f,g=weights[a]
            u,v=times(u,f),times(v,g)
        w=u[0]+v[1]
        for _,mask in outer:
            j=sum(z[k] for k in mask)
            w*=phase_power(cp,sp,dp,j,len(mask))[0]
        total+=w
    return F(total,D)

def energy(s,h,nbr,t,p,q):
    # Count equal local inputs only after enumerating all sites.
    groups=Counter()
    for i,row in enumerate(nbr):
        ns=sorted(row)
        others={a for b in ns for a in nbr[b] if a!=i}
        masks=tuple(sorted((t[a],tuple(k for k,b in enumerate(ns) if a in nbr[b])) for a in others))
        groups[(i//s+i%s)%2,t[i],tuple(t[b] for b in ns),masks]+=1
    val=slope=F(0)
    for (odd,angle,near,outer),count in groups.items():
        if odd:
            der=half_B(angle,near,outer,phase(p),phase(q))
            contribution=h*der
        else:
            contribution,der=half_A(angle,near,outer,h,phase(p),phase(q))
        val-=count*contribution
        slope-=count*der
    return val,slope

def sep_floor(h,nbr,m):
    check(min(m)>0)
    val=F(0)
    for i,row in enumerate(nbr):
        c=F(sum(m[j] for j in row),2*m[i])
        val-=h if 2*c<=h else c+h*h/(4*c)
    return val

def down(x):
    return F((x*10**10).__floor__(),10**10)

def run(repo,witness):
    cases=inputs(repo)
    check(witness.keys()==cases.keys())
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('instance L U_fixed U U_site separable_floor sep_gap relative_width'.split())
    for name,(s,h,L,U0) in cases.items():
        edges,nbr=graph(s)
        n=s*s
        w=witness[name]
        check(set(w)==set('tpqm'))
        for k in 'tpqm':
            check(len(w[k])==(n if k in 'tm' else len(edges)))
            check(all(type(x)==int for x in w[k]))
        check(len(set(w['p']))==len(set(w['q']))==1)
        trial,_=energy(s,h,nbr,w['t'],w['p'][0],w['q'][0])
        S=down(sep_floor(h,nbr,w['m']))
        U=-down(-trial)
        check(L<trial<=U<S<=U0<0,name)
        writer.writerow([name,L,U0,U,U/n,S,S-U,(U-L)/(-U)])

if __name__=='__main__':
    run(sys.argv[1],json.loads(Path(__file__).with_name('witness.json').read_bytes()))
