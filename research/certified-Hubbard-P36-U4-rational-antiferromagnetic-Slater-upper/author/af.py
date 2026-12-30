from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
from collections import Counter
import json,sys
z=(2,1,-1,-2,-1,1);eps=lambda k:-z[k//6]-z[k%6]
def qpartner(k):return ((k//6+3)%6)*6+(k%6+3)%6
def pairs():
    seen=set();out=[]
    for k in range(36):
        if k in seen:continue
        j=qpartner(k);assert j!=k and qpartner(j)==k and eps(j)==-eps(k)
        u,v=sorted((k,j),key=lambda x:(eps(x),x));assert eps(u)<=0
        out.append((u,v,eps(u)));seen.update((u,v))
    assert len(out)==18 and len(seen)==36 and Counter(-e for _,_,e in out)=={0:5,1:4,2:4,3:4,4:1}
    return sorted(out)
def exact_round(x):
    n,d=x.as_integer_ratio()
    assert n>=0 and d>0
    num=n*2**40;k,r=divmod(num,d)
    if 2*r>=d:k+=1
    assert 0<=k<=2**40
    return k
def propose():
    pr=pairs()
    with localcontext() as ctx:
        ctx.prec=80
        lo,hi=D(0),D(2)
        for _ in range(160):
            mid=(lo+hi)/2
            value=D(4)/D(36)*sum((D(e*e)+mid*mid).sqrt()**(-1) for u,v,e in pr)
            if value>1:lo=mid
            else:hi=mid
        delta=(lo+hi)/2
        lam={0:D(1)}
        for e in range(1,5):lam[e]=delta/((D(e*e)+delta*delta).sqrt()+D(e))
        q={e:exact_round(x) for e,x in lam.items()}
        out=dict(precision=80,steps=160,bracket=[str(lo),str(hi)],delta=str(delta),native_lambda={str(e):str(x) for e,x in lam.items()},q_denominator=2**40,q_numerator={str(e):x for e,x in q.items()},pairs=[list(row) for row in pr])
    Path('candidate.json').write_text(json.dumps(out,indent=2)+'\n')
    print('frozen candidate only; no energy evaluated')
def score():
    c=json.loads(Path('candidate.json').read_text())
    pr=pairs();assert c['pairs']==[list(p) for p in pr] and c['q_denominator']==2**40
    lam={int(e):F(x,2**40) for e,x in c['q_numerator'].items()};assert set(lam)==set(range(5)) and lam[0]==1 and all(0<=x<=1 for x in lam.values())
    a={e:(1-x*x)/(1+x*x) for e,x in lam.items()}
    b={e:2*x/(1+x*x) for e,x in lam.items()}
    K=2*sum(e*a[-e] for _,_,e in pr)
    m=sum(b[-e] for _,_,e in pr)/36
    assert 0<=m<=F(1,2)
    sites=[]
    for x in range(6):
        for y in range(6):
            stag=(-1)**(x+y);up=F(1,2)+stag*m;dn=F(1,2)-stag*m
            assert 0<=up<=1 and 0<=dn<=1 and up+dn==1
            sites.append((x,y,up,dn,up*dn))
    assert sum(x[2] for x in sites)==18 and sum(x[3] for x in sites)==18
    Docc=sum(x[4] for x in sites)
    assert Docc==36*(F(1,4)-m*m)
    E=K+4*Docc;t=E*10**10;digits=-((-t.numerator)//t.denominator);U=F(digits,10**10)
    assert E<=U and U-E<F(1,10**10) and E>=F('-31.791384')
    # Explicit physical periodic bond list; pair Fourier kinetic formula incorporates these bonds.
    bonds=set()
    for x in range(6):
        for y in range(6):
            r=x*6+y
            for s in (((x+1)%6)*6+y,x*6+(y+1)%6):bonds.add(tuple(sorted((r,s))))
    assert len(bonds)==72
    Path('sites.tsv').write_text('\n'.join('\t'.join(map(str,row)) for row in sites)+'\n')
    Path('bonds.tsv').write_text('\n'.join(f'{x}\t{y}' for x,y in sorted(bonds))+'\n')
    out=dict(kinetic=str(K),staggered_density_m=str(m),double_occupancy=str(Docc),interaction=str(4*Docc),raw_total=str(E),raw_display=float(E),outward_total=str(U),outward_display=f'{digits/10**10:.10f}',material_gate='-55/2',material_pass=E<=F('-27.5'),stretch_gate='-28',stretch_pass=E<=F('-28'),known_lower='-31.791384',width_outward=str(U-F('-31.791384')),prev_verified_upper='-26.6475229318',pending_lowkin_upper='-26.9310769396')
    Path('exact.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if sys.argv[1]=='propose':propose()
elif sys.argv[1]=='score':score()
else:raise ValueError('mode')
