from fractions import Fraction as F
from math import isqrt,factorial
import json
from pathlib import Path
PI=F('3.141592653589793238462643383279');PU=PI+F(1,10**30)
def atan(x,n):
 a=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(n));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
a,b=atan(F(1,2),60);c,e=atan(F(1,3),60);assert PI<4*(a+c)<=4*(b+e)<PU
S=10**12
def up(x):return F(-((-x.numerator*S)//x.denominator),S)
def down(x):return -up(-x)
def sl(x):
 assert x>=0
 return F(isqrt(x.numerator*S*S//x.denominator),S)
def su(x):return sl(x)+F(1,S)
def freeK(N,bc):
 if bc=='A':
  assert N%4==0
  sinlo=PI/N-(PU/N)**3/6
  assert sinlo>0
  return down(-4/(N*sinlo))
 assert bc=='O' and N%2==0
 # exact single-particle open sine-wave hopping eigenvalues −2 cos(jπ/(N+1)).
 c=sum(sum((-1)**i*(PI*j/(N+1))**(2*i)/factorial(2*i) for i in range(13))for j in range(1,N//2+1))
 return down(-4*c/N)
D=json.loads(Path('updated_diagnostics_inputs.json').read_text());lo={a:F(b) for a,b in D['lower']};rho=F(4,5);cstar=F(16,5);Ueffstar=F(-27,5)
rows=[]
for key,upval in D['target']:
 u=F(upval);src=[r for r in D['sources']if r['id'].split('/')[1].startswith(key+'_')]
 src.sort(key=lambda r:r['params']['g']);assert len(src)==3
 N=src[0]['N'];bc=src[0]['boundary'];assert all(r['N']==N and r['boundary']==bc and r['params']['N_up']==N//2==r['params']['N_dn'] and r['params']['U']==1 and r['params']['w']==5 and r['params']['t']==1 for r in src)
 gs=[F(str(r['params']['g'])) for r in src];assert gs[-1]==4
 L=[lo[r['id']]for r in src]
 # Bound from exact physical source secant.
 sec=[(u-L[i])/(4-gs[i])+2*rho for i in range(2)]
 # Electronic lower floors T+Ueff_i D/L>=L_i+c_i, obtained before dropping residual square;
 # free kinetic lower is also electronic floor at Ueff=0.
 k=freeK(N,bc)
 cs=[g*g/5 for g in gs];ef=[1-2*c for c in cs]
 assert ef[-1]==Ueffstar
 anchors=[(ef[i],L[i]+cs[i],src[i]['id'])for i in range(3)]+[(F(0),k,'free kinetic')]
 # P<=p_i(D)=(u+cstar−electronic_floor+(ueff_i-ueffstar)D)/5.
 slopes=[(x-Ueffstar)/5 for x,y,s in anchors]
 intercept=[(u+cstar-y)/5 for x,y,s in anchors]
 assert all(s>=0 for s in slopes)
 dm=F(0)
 for a,b in zip(slopes,intercept):
  if a>0:dm=max(dm,-b/a)
  else:assert b>=0
 assert 0<dm<F(1,2)
 def Pmax(d):return min(a*d+b for a,b in zip(slopes,intercept))
 ptotal=Pmax(F(1,2));assert 0<=ptotal<1
 # Profile monotone as min increasing affine; per-bin outward C, phonon number and joint occupation.
 vals=[]
 for j in range(4096):
  x=dm+(F(1,2)-dm)*j/4096;y=dm+(F(1,2)-dm)*(j+1)/4096
  p=Pmax(y);assert p>=0
  R=2*su(2*y*p)
  c_hi=-4*rho*x+R;c_lo=-4*rho*y-R
  z=max(F(0),rho*sl(2*x)-su(p))
  # since centered b=(B-rho δn), global average b occupancy =rho²+||centered||².
  ph_lo=rho*rho+z*z;ph_hi=rho*rho+(rho*su(2*y)+su(p))**2
  even_vac=2*x-p;double_vac=x-p
  vals.append((c_lo,c_hi,ph_lo,ph_hi,even_vac,double_vac))
 C_lo=min(v[0] for v in vals);C_hi=min(min(sec),max(v[1]for v in vals));assert C_hi<0
 P_lo=max(min(v[2]for v in vals),rho*rho+C_hi*C_hi/4)
 out=dict(id=src[-1]['id'],u=str(u),lower=str(L[-1]),kinetic_lower=str(k),
   secants=[str(up(z))for z in sec],D_lower=str(down(dm)),P_residual_upper=str(up(ptotal)),
   cond_vac_lower=str(down(1-ptotal)),C_lower=str(down(C_lo)),C_upper=str(up(C_hi)),
   operator_C_upper=str(up(max(v[1]for v in vals))),
   phonon_number_lower=str(down(P_lo)),phonon_number_upper=str(up(max(v[3]for v in vals))),
   joint_even_vac_lower=str(down(min(v[4]for v in vals))),joint_double_vac_lower=str(down(min(v[5]for v in vals))),
   homogeneous_product_excluded=True,product_mean_density_variance_lower=str(down(-C_hi/(2*rho))),
   envelope=[[str(a),str(b),s]for a,b,(_,_,s)in zip(slopes,intercept,anchors)])
 rows.append(out)
assert rows==json.loads(Path('updated_diagnostics_results.json').read_text())
print('conditional on seam audit and new upper: updated3 diagnostics exact PASS')
