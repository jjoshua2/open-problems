# Training-only: six rs=22 cells. Fit one scale per contrast for each candidate second row.
import sys; sys.argv=['x']
exec(open('/workspace/o23_shell_response/train_candidates.py').read().split('np.set_printoptions')[0])
L=['map','amplitude','interaction','both']
cands=list(T['equal']['rows'])
for j,lab in enumerate(L):
  print('=====',lab)
  for cn in cands:
    xs=[];ys=[];ss=[];base=[]
    for n in names:
      d=T[n]
      for i,t in enumerate(['along','null']):
        xs.append(2*d['rows'][cn]@d['B'][i]); ys.append(d['fin'][t][j]); ss.append(d['se'][t][j])
        if t=='along':
          E=d['E']; base.append(2*(E[0]@d['B'][0])*[1,-1,0,0][j])
        else: base.append(0.0)
    xs,ys,ss,base=map(np.array,(xs,ys,ss,base))
    resid=ys-base
    wt=1/ss**2
    c=(wt*xs*resid).sum()/(wt*xs*xs).sum()
    chi0=(wt*resid**2).sum(); chi1=(wt*(resid-c*xs)**2).sum()
    # sign consistency: correlation
    print('  %-10s c=%8.4f  chi2 one-scalar %6.1f  chi2 two-dir %6.1f (12 dof-ish)  pred-by-cell %s'%(cn,c,chi0,chi1,' '.join('%5.1f'%(c*x) for x in xs)))
  print('   resid obs (meas - one-scalar), order along/null per cell:', ' '.join('%5.1f'%x for x in resid))
