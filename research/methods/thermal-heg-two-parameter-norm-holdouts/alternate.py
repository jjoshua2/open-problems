from fractions import Fraction as F
from mpmath import iv
import json,sys
iv.dps=70;I=iv.mpf; pi=iv.pi
def q(x):return I(x.numerator)/x.denominator
def lo(x):
 s,m,e,b=x._mpi_[0];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def hi(x):
 s,m,e,b=x._mpi_[1];return F((-1 if s else 1)*m*2**max(e,0),2**max(-e,0))
def fl(x,n=9):return F((x*10**n).numerator//(x*10**n).denominator,10**n)
def floor_surface(g,t):
 # constraints (g-t*x)/(1-t) in [0,2]; split lower anchor segments.
 A={F(0):F('-.530661869'),F('.5'):F('-2.633437')/4,F(1):F('-.81741107'),F(2):F('-.297648')*4}
 B={F(0):F('.27623764'),F('.5'):F('.1252875'),F(2):F('-.5497125')}
 def inter(x,a,b,y,z):return ((b-x)*y+(x-a)*z)/(b-a)
 vals=[]
 for a,b in zip(sorted(A),sorted(A)[1:]):
  for c,d in zip(sorted(B),sorted(B)[1:]):
   l=max(a,(g-(1-t)*d)/t);u=min(b,(g-(1-t)*c)/t)
   if l>u:continue
   for x in [l,u]:
    z=(g-t*x)/(1-t); vals.append((1-t)*inter(z,c,d,B[c],B[d])+t*inter(x,a,b,A[a],A[b]))
 return max(vals)/(g*g)
n=3/(32*pi);TF=(9*pi/32)**(I(2)/3)/2
rows=json.loads(sys.argv[1]);raw=json.loads(sys.argv[2]);params=[F('.244526030'),F('.065133109')];mus=[F('.115070630'),F('-.148498134')]
for i,(target,mu,M) in enumerate(zip(rows,mus,params)):
 a,t=F(target['rs'])/2,F(target['theta']);T=q(t)*TF;beta=1/T
 assert all(F(raw[j]['g'])==a and F(raw[j]['tau'])==t and bool(raw[j]['use_norm'])==(j%2==1) for j in [2*i,2*i+1])
 A,B=raw[2*i:2*i+2];assert all(A[k]==B[k] for k in ['lambda_rank','jumps','norm_rebate','baseline_lower','upper'])
 assert sum(F(d) for _,d in A['jumps'])<F(A['lambda_rank']) and all(F(d)>=0 for _,d in A['jumps'])
 G=F(B['raw_lower'])-F(A['raw_lower']);assert G==F(target['raw_gain'])>0
 direct=T/n*q(F(A['norm_rebate'])/a**2)
 assert hi(direct)<G
 assert F(target['norm'])==fl(F(B['raw_lower']),8) and F(target['no_norm'])==fl(F(A['raw_lower']),8)
 upper=min(F('.763143205828')-t*F('1.266480344354')-a*F('.191065489890'),
              F('.276238')-a*F('.2290825'),
              F('.781172130520')-t*F('1.311833991865')-a*F('.086924699237'))/a**2
 assert upper==F(target['upper'])>F(target['norm'])
 c=(F(1,8)+M)/(F('.45')*t);bf=F('.94')*t;bg=2*bf
 mm=(pi*q(F('.45')*t))**2/q(bf)-q(c);assert mm>0 and 1-iv.exp(-mm)>q(F(1,2)) and 2*iv.exp(q(c))<6
 # Exact broad Gaussian full moment integral and direct tail bound, independently explicit.
 m0=6*iv.exp(5)*iv.sqrt(pi*q(bg))*(q(F(25,16))+q(F(5,4)*bg)+q(F(3,4)*bg*bg))
 h=F(1,50);k=F(18);trap=2*m0/(iv.exp(pi/q(h))-1)
 ratio=(1+q(h/k))**4*iv.exp(-q((2*k*h+h*h)/bg));tail=6*q(h*k**4)*iv.exp(-q(k*k/bg))/(1-ratio)
 ct=6*q(bg*(k+bg/(2*k)))*iv.exp(-q(k*k/bg))/(4*pi*pi)
 assert hi(trap+tail)<F('1e-40') and hi(ct)<F('1e-40')
 # Alternative f=z/(1+z) and explicit incomplete Gaussian tail moment recurrence.
 h=F(1,1000); k=F(18); m=q(mu);S=I(0)
 for j in range(int(k/h)):
  l=h*j;r=l+h;z=iv.exp(beta*(m-q(l*l/2)))
  S+=q(h*r**4)*z/(1+z)
 b=F('.94')*t; e=iv.exp(beta*m-q(k*k/b));R0=e*q(b/(2*k)); R2=e*q(b*k/2)+q(b/2)*R0; R4=e*q(b*k**3/2)+q(3*b/2)*R2
 p=beta/(6*pi*pi)*(S+R4)
 f=(m-2*T/n*p-q(a)*I('.898334805074170')/2)/q(a*a)
 assert fl(lo(f))==F(target['basic'])<F(target['norm'])
 if t<1:assert floor_surface(a,t)==F(target['prior_surface'])<F(target['norm'])
 else: assert target['prior_surface'] is None
 # Direct-log pressure, alternative matched mu; lower generally sharper than by-parts rectangle.
 D=I(0)
 for j in range(int(k/h)):
  l=h*j;r=l+h;z=iv.exp(beta*(m-q(l*l/2)))
  D+=q(h*r*r)*iv.ln(1+z)
 p_direct=(D+R2)/(2*pi*pi)
 f_direct=(m-2*T/n*p_direct-q(a)*I('.898334805074170')/2)/q(a*a)
 assert fl(lo(f_direct))<F(target['norm'])
 print('direct-log elementary',str(fl(lo(f_direct))))
 print("PASS",a,t,"gain_uHa",float(G*10**6),"direct_uHa",[float(lo(direct)*10**6),float(hi(direct)*10**6)],"strip_mm",float(lo(mm)),"trap_tail",float(hi(trap+tail)),"continuous_tail",float(hi(ct)),"basic",str(fl(lo(f))),"prior",target['prior_surface'])
