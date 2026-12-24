# Training-only exploration: six rs=22 cells. No holdout or fresh cell is read here.
import spin_rank as rk, spin_null as sn, numpy as np, json
rk.rd.register()
names=['equal','middle','high','control','polar','outer']
fin=json.load(open('/workspace/o23_shell_response/finite/finite_all.json'))
L=['map','amplitude','interaction','both']
def lin(n):
  folder,k=rk.sm.inputs(n)
  y=np.load(rk.Path(folder,k+'_arms.npz'))['z'][1:5]
  v=np.load(rk.Path('spin26',n+'_jets.npz'))['z']
  return rk.gradient(y,v)
T={}
for n in names:
  folder,k=rk.sm.inputs(n)
  B,pred=sn.choose(k)
  th=rk.sr.theory(k); E=th['exact']; K=th['w']*th['S']; w=th['w']; S=th['S']; h=th['H']; F=th['A']
  Y=lin(n)
  q2=sn.sr.sp.sr.wave(rk.box(k)[0])**2
  mis=F+h*(1/S-1)   # mismatch of the two spectral shapes
  rows={'oscA+oscM':E[0]+E[1],'oscI':E[2],'oscG':E.sum(0),'w*mis':w*mis,'K*mis':K*mis,'wh':w*h,'K':K,'w':w,'Kq2':K*q2}
  T[n]=dict(B=B,rows=rows,Y=Y,fin={t:np.array([fin[n][t]['paired'][j][0] for j in L]) for t in ['along','null']},
            se={t:np.array([fin[n][t]['paired'][j][1] for j in L]) for t in ['along','null']},E=E,K=K)
np.set_printoptions(precision=2,suppress=True,linewidth=220)
for n in names:
  d=T[n]; B=d['B']
  print(n,' lin G row', np.round(d['Y'].sum(0),2))
  print('    finite null',np.round(d['fin']['null'],2),'se',np.round(d['se']['null'],2),' finite along',np.round(d['fin']['along'],2))
  for cn,c in d['rows'].items():
    print('     %-10s'%cn,'2*row.Bnull %8.3f   2*row.Balong %8.3f'%(2*c@B[1],2*c@B[0]))
