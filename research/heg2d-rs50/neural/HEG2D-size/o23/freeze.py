# SPDX-License-Identifier: Apache-2.0
"""O-23 pre-registration. Uses ONLY the six rs=22 training cells' finite contrasts (already in finite_all.json)
and analytic oscillator rows. Writes frozen.json with the second-direction form, scales and signs, plus
predictions (with frozen signs) for the retrospective cells and the fresh holdout cells.
No holdout measurement is read."""
import spin_rank as rk, spin_null as sn, numpy as np, json, hashlib, datetime
rk.rd.register()
train=['equal','middle','high','control','polar','outer']
retro=['r08','r10','r12','r25a','r25b','dense']
fresh={'f20':'future/29_P_29_0_20','f40':'future/29_P_29_0_40','f35':'blind/29_P_29_0_35','f30x':'crossed/26_P_13_13_30',
       'f20h':'half/37_P_37_0_20','f20c':'charge/42_P_21_21_20','f30b18':'breadth/18_P_9_9_30','f30b58':'breadth/58_P_29_29_30','f40c':'charge/37_P_37_0_40'}
L=['map','amplitude','interaction','both']
fin=json.load(open('/workspace/o23_shell_response/finite/finite_all.json'))
def cell_rows(k):
  B,pred=sn.choose(k)
  th=rk.sr.theory(k); E=th['exact']
  rho2=E.sum(0)          # second response row: full oscillator net row chi_M + chi_A + chi_I
  return B,E,rho2
# --- fit on training cells only: both probe directions (along, null), inverse-variance weights
fit={}
for j,lab in enumerate(L):
  xs=[];ys=[];ss=[]
  for n in train:
    folder,k=rk.sm.inputs(n)
    B,E,rho2=cell_rows(k)
    for i,t in enumerate(['along','null']):
      base = 2*E[0]@B[i] if lab=='map' else (-2*E[0]@B[i] if lab=='amplitude' else 0.0)
      xs.append(2*rho2@B[i]); ys.append(fin[n][t]['paired'][lab][0]-base); ss.append(fin[n][t]['paired'][lab][1])
  xs,ys,ss=map(np.array,(xs,ys,ss)); wt=1/ss**2
  c=(wt*xs*ys).sum()/(wt*xs*xs).sum()
  # delete-one-cell jackknife of c
  jk=[]
  for m in range(6):
    idx=[q for q in range(12) if q//2!=m]
    jk.append((wt[idx]*xs[idx]*ys[idx]).sum()/(wt[idx]*xs[idx]*xs[idx]).sum())
  jk=np.array(jk); se=np.sqrt((jk-jk.mean()).var()*5/6*6/5*5/6)  # placeholder replaced below
  se=np.sqrt(5/6*np.sum((jk-jk.mean())**2))
  fit[lab]=dict(c=float(c),jackknife_se=float(se),sign=int(np.sign(c)),chi2_one=float((wt*ys**2).sum()),chi2_two=float((wt*(ys-c*xs)**2).sum()))
rule=dict(
  description='Two-direction rule: delta(M,A,I) = (1,-1,0) chi.b + (c_M, c_A, c_I) rho2.b, rho2 = chi_M + chi_A + chi_I (full diagonal oscillator net row). Finite +B/-B contrasts are twice the derivative.',
  second_row='rho2_q = exact[0]+exact[1]+exact[2] from spin_response.theory(k)',
  training_cells=train, fit=fit,
  frozen_signs={lab:fit[lab]['sign'] for lab in L[:3]},
  frozen_sign_G=int(np.sign(fit['map']['c']+fit['amplitude']['c']+fit['interaction']['c'])),
  success_criteria='(1) On the fresh cells, the observed perpendicular (null-direction) M residual has the frozen sign of c_M*rho2.B1 in a majority of cells where |obs| > 1 SE, and the pooled sign agrees. (2) The two-direction rule reduces the paired residual of the net G (and of M) along both probe directions relative to the one-scalar rule, with the reduction exceeding its paired SE when pooled over fresh cells.',
  written_utc=datetime.datetime.utcnow().isoformat()+'Z')
preds={}
def predict(k):
  B,E,rho2=cell_rows(k)
  out={}
  for i,t in enumerate(['along','null']):
    one=np.array([2*E[0]@B[i], -2*E[0]@B[i], 0.0]); one=np.append(one,one.sum())
    add=np.array([fit[l]['c']*2*rho2@B[i] for l in L[:3]]); add=np.append(add,add.sum())
    out[t]=dict(one_scalar=one.tolist(),second=add.tolist(),two_direction=(one+add).tolist(),rho2_dot=float(2*rho2@B[i]),B=B[i].tolist())
  return out
for n in train+retro:
  preds[n]=predict(rk.sm.inputs(n)[1]); preds[n]['k']=rk.sm.inputs(n)[1]
for n,p in fresh.items():
  preds[n]=predict(p.split('/')[1]); preds[n]['k']=p
rule['predictions']=preds
s=json.dumps(rule,indent=1,sort_keys=True)
open('/workspace/o23_shell_response/frozen.json','w').write(s)
print(json.dumps({k:v for k,v in rule.items() if k!='predictions'},indent=1))
for n,p in preds.items():
  print('%-7s'%n, p['k'], ' | '.join('%s: one %s  +second %s'%(t, np.round(p[t]['one_scalar'],2).tolist(), np.round(p[t]['second'],2).tolist()) for t in ['along','null']))
print('sha256', hashlib.sha256(s.encode()).hexdigest())
