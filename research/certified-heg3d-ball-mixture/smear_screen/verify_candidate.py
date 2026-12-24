"""Exact feasibility/constant check only; does not certify the screened scalar integral."""
from fractions import Fraction as Q
import json
W=json.load(open('ballmix_rational_candidate.json'))
r=list(map(Q,W['radii']));w=[Q(x,W['mass_den']) for x in W['mass_num']]
assert len(r)==len(w) and all(x>0 for x in r) and all(x>=0 for x in w) and sum(w)==1
A=sum(u*v*(Q(3,2)/max(x,y)-Q(3,10)*min(x,y)**2/max(x,y)**3) for x,u in zip(r,w) for y,v in zip(r,w))
C=A/2;B=Q(3,10)*sum(u*x*x for x,u in zip(r,w))
assert C==Q(W['Cself_exact']) and B==Q(W['Cback_exact'])
assert Q(W['b'])>0
active=[x for x,u in zip(r,w) if u>0]
print(json.dumps({'valid_probability_measure':True,'nonzero_components':len(active),'max_nonzero_radius':str(max(active)),'Cself_exact':str(C),'Cback_exact':str(B),'Cself_display':float(C),'Cback_display':float(B),'b':W['b'],'mu_bare':W['mu_bare'],'note':'Exact candidate parameters only; scalar continuum result is not certified.'},indent=2))
