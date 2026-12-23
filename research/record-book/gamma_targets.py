"""Corrected fixed-node targets at the Gamma point for the fcc fluids: listed (twist-averaged) FN-DMC + lam*dT/rs^2."""
import sys
from partial import D
import numpy as np, csv
P={r['instance_id']:r for r in csv.DictReader(open('data/progress.csv'))}
cells={}
for (rs,m),L in D.items():
    for q in L: cells.setdefault(q[9],dict(rs=rs,N=q[0],nu=q[1],nd=q[2],z=q[3],dT=q[6],closed=q[8]))[m]=(q[4],q[5])
gain={}   # SJ -> SJB fixed-node gain by (rs) where both exist
for c in cells.values():
    if 'FN-DMC SJB' in c and 'FN-DMC SJ' in c: gain.setdefault((c['rs'],c['z']>.99),[]).append(c['FN-DMC SJ'][0]-c['FN-DMC SJB'][0])
g=lambda rs,pol:np.interp(rs,sorted({k[0] for k in gain if k[1]==pol}),[np.mean(gain[(r,pol)]) for r in sorted({k[0] for k in gain if k[1]==pol})])
rows=[]
for i,c in cells.items():
    lam=1.3+(1.6-1.3)*c['z']**2; dl=0.25
    base='FN-DMC SJB' if 'FN-DMC SJB' in c else 'FN-DMC SJ'
    if base not in c: continue
    e=c[base][0]-(0 if base.endswith('B') else g(c['rs'],c['z']>.99)*(1 if c['z']>.99 or c['z']<.01 else (1-c['z']**2)+0.5*c['z']**2))
    t=e+lam*c['dT']; v=min((c[m][0],m) for m in c if m in('VMC SJ','VMC SJB'))
    rows.append((v[0]-t,i,c,t,dl*abs(c['dT']),v,e))
rows.sort(key=lambda r:-r[0]/abs(r[3]))
print(len(rows),'cells; backflow gain of the nodes by density',{k:round(float(np.mean(v)),1) for k,v in gain.items()})
for r in rows[:45]: print('%-34s best var %10.1f (%s)  listed proj %10.1f  Gamma target %10.1f +-%4.1f  room %6.1f = %.2f%%   naive gap %6.1f'%(r[1],r[5][0],r[5][1],r[2].get('FN-DMC SJB',r[2].get('FN-DMC SJ'))[0],r[3],r[4],r[0],100*r[0]/abs(r[3]),r[5][0]-r[2].get('FN-DMC SJB',r[2].get('FN-DMC SJ'))[0]))
with open('data/fcc_gamma_targets.csv','w',newline='') as h:
    w=csv.writer(h); w.writerow(['instance_id','rs','N_up','N_dn','closed_shell_at_gamma','best_variational_uHa_per_e','method','listed_projected_uHa_per_e','shell_shift_uHa_per_e','gamma_target_uHa_per_e','target_sigma','room_uHa_per_e','room_percent'])
    for r in rows:
        c=r[2]; lam=1.3+0.3*c['z']**2; w.writerow([r[1],c['rs'],c['nu'],c['nd'],c['closed'],round(r[5][0],2),r[5][1],round(c.get('FN-DMC SJB',c.get('FN-DMC SJ'))[0],2),round(lam*c['dT'],2),round(r[3],1),round(r[4]+1.5,1),round(r[0],1),round(100*r[0]/abs(r[3]),3)])
