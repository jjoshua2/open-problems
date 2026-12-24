"""Exact rational two-dimensional finite jellium lower certificate.
Only standard library; no numerical fitting or transcendental libraries needed.
"""
from fractions import Fraction as Q
from math import isqrt
import itertools,json
from pathlib import Path
D=10**35
def sqrt_bounds(x):
    x=Q(x); lo=Q(isqrt(x.numerator*D*D//x.denominator),D)
    assert lo*lo<=x<(lo+Q(1,D))**2
    return lo,lo+Q(1,D)
def atan(q,m):
    s=sum(((-1)**i*Q(1,q**(2*i+1)*(2*i+1)) for i in range(m)),Q())
    t=s+(-1)**m*Q(1,q**(2*m+1)*(2*m+1));return min(s,t),max(s,t)
a,b=atan(5,40);c,d=atan(239,16);pi_lo=16*a-4*d;pi_hi=16*b-4*c
sqrt3_lo,sqrt3_hi=sqrt_bounds(3)
W=json.load(open('witness.json'))
rshell=[Q(r,W['radius_den']) for r in W['radius_num']]
mass=[Q(w,W['mass_den']) for w in W['mass_num']]
assert len(rshell)==len(mass) and all(r>0 for r in rshell) and all(w>=0 for w in mass) and sum(mass)==1
A=Q(0);B=Q(0)
for r,w in zip(rshell,mass):
    for s,z in zip(rshell,mass):
        u=max(r,s);v=min(r,s)
        A+=w*z/u;B+=w*z*(u+v*v/(3*u))
Clo,Chi=sqrt_bounds(A*B)
# uniform 3D volume ball independent reference check: A=6/5, B=36/35.
Ulo,Uhi=sqrt_bounds(Q(216,175))
assert Chi<Ulo
coefficient=Q((Chi*10**10).__ceil__(),10**10)
assert coefficient*coefficient>=A*B
print(json.dumps({'shells':len(mass),'A_exact':str(A),'B_exact':str(B),'coefficient_lower':float(Clo),'coefficient_upper':str(coefficient),'uniform_ball_coefficient':float(Ulo)}),flush=True)
meta=json.load(open('metadata.json'))
def fill(n,shape):
    # Exact integer reciprocal metric, Pauli occupation order and rigorous support.
    if n==0:return 0,0
    M=1
    while True:
        vals=sorted((x*x+y*y if shape=='square' else x*x-x*y+y*y) for x,y in itertools.product(range(-M,M+1),repeat=2))
        if len(vals)>=n:
            edge=Q((M+1)**2)*(1 if shape=='square' else Q(3,4))
            # Triangular q²>=3/4 max(|x|,|y|)² by completing square.
            if vals[n-1]<edge:return sum(vals[:n]),M
        M*=2
def frac_floor(x,n=10**9):return Q((x*n).__floor__(),n)
out=[]
for row in sorted(meta['instances'],key=lambda x:(x['lattice'],x['n_sites'],Q(str(x['params']['rs'])))):
    p=row['params'];N=row['n_sites'];rs=Q(str(p['rs']))
    up,dn=p['N_up'],p['N_dn'];shape=row['lattice']
    assert row['model']=='HEG2D' and row['boundary']=='P' and shape in ('square','triangular') and p['twist']=='Gamma' and up+dn==N
    Ku,Mu=fill(up,shape);Kd,Md=fill(dn,shape);K=Ku+Kd
    # Area A=pi N rs². Square reciprocal k²=4pi²/A * qint.
    # Triangular primitive basis 60°: k²=8pi²/(sqrt(3) A) * qint.
    factor_lo=2*pi_lo if shape=='square' else 4*pi_lo/sqrt3_hi
    factor_hi=2*pi_hi if shape=='square' else 4*pi_hi/sqrt3_lo
    kin_lo=factor_lo*K/(N*N*rs*rs);kin_hi=factor_hi*K/(N*N*rs*rs)
    lo=frac_floor(kin_lo-coefficient/rs)
    # Lower estimate from previous simple uniform ball proof, upper enclosure for comparison.
    unif_hi=kin_hi-Ulo/rs
    assert lo>unif_hi
    vmc=min(row['vmc'])/N if row['vmc'] else None
    d={'id':row['instance_id'],'N':N,'Nup':up,'Ndn':dn,'rs':str(rs),'geometry':shape,'lower_rational':str(lo),'lower_total_Ha_rational':str(lo*N),'kinetic_integer_sum':K,'kinetic_grid_R':max(Mu,Md),'kinetic_lower':float(kin_lo),'kinetic_upper':float(kin_hi),'uniform_ball_comparison_upper':float(unif_hi),'strict_improvement_over_uniform_ball':float(lo-unif_hi),'official_metadata_blob_sha':row['sha'],'official_best_listed_VMC_Ha_per_e':vmc}
    print(json.dumps(d),flush=True);out.append(d)
assert len(out)==len(meta['instances'])==73
Path('registry.json').write_text(json.dumps({'metadata_commit':meta['commit'],'rules_blob_sha':meta['rules_blob_sha'],'count':len(out),'unit':'Hartree/electron','coefficient_upper':str(coefficient),'certificates':out},indent=2)+'\n')
print('all 73 exact rational 2D finite lower rows verified')
