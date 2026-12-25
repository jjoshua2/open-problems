# Independent tighter, directed N64 periodic quadrature of every published U=0 pressure lower.
from pathlib import Path
from fractions import Fraction as F
import json,sys
sys.path.insert(0,'qmbl_hubbard_gt_patch')
from intervals import I,PI,cos,exp,log,expand
A={tuple(map(F,k.split(':'))):F(v)for k,v in json.load(open('qmbl_hubbard_pressure_joint_audit/free.json')).items()}
mus={F('.3'):['-2.8239','-4.1137','-7.2805','-14.0508'],F('.6'):['-1.4311','-2.0558','-3.5837','-6.8777'],F('.875'):['-.4276','-.6145','-1.0659','-2.0415'],F(1):['0']*4}
N=64;h=N//2
x=[cos(PI*F(2*i+1,N))for i in range(h)]
# A=1/2 analytic strip, |Im z|<1.1, positive-real log branch. Full tensor error 4M/(e^(N/2)-1).
den=(exp(F(N,2))-1).lower()
out=[]
for n,ms in mus.items():
 for t,m in zip([1,2,4,8],ms):
  mu=F(m);s=I(0)
  # Diagonal + off-diagonal separate weighted sum independently of author two-loop form.
  for i in range(h):
   for j in range(i,h):
    s+=(1 if i==j else 2)*log(1+exp((2*(x[i]+x[j])+mu)/t))
  s=expand(s/h**2,4*(4+(5+abs(mu))/t)/den)
  lower=mu*n-2*t*s.upper()
  assert lower>=A[n,F(t)]
  out.append({'n':str(n),'T':t,'lower':str(lower),'archived':str(A[n,F(t)]),'gain':str(lower-A[n,F(t)])});print(n,t,float(lower-A[n,F(t)]),flush=True)
Path('qmbl_hubbard_pressure_joint_audit/free_check.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS all16 strictly more precise directed U=0 anchors')
