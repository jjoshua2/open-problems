"""Var/(E-E0) for the electron gas, with E0 from the size formula (line of the best states). Units: plasma frequency and Fermi energy."""
import sys
from groups import *
import pickle,numpy as np
R={r['id']:r for r in pickle.load(open('data/room.pkl','rb'))}
T={}
import csv
for r in csv.DictReader(open('data/fcc_gamma_targets.csv')): T[r['instance_id']]=float(r['gamma_target_uHa_per_e'])
out=[]
for i,rr in byid.items():
    if i not in R: continue
    q=R[i]; 
    for r in rr:
        if r['bt']!='variational' or not r['var']: continue
        N=q['N']; e=r['E']/N*1e6; v=r['var']/N
        e0=T.get(i) or (None if q['line'] is None else q['base']+q['line'])
        if e0 is None: continue
        room=e-e0
        if room<=0: continue
        rs=q['rs']; wp=np.sqrt(3)/rs**1.5 if q['dim']==3 else np.sqrt(2)/rs**1.5
        ef=((9*np.pi/4)**(2/3)/2 if q['dim']==3 else 1.0)/rs**2
        D=v/(room*1e-6); out.append((q['dim'],q['z'],rs,N,r['method'],str(r['ansatz'])[:22],str(r['ref'])[:22],room,v,D/wp,D/ef,(E:=e)))
out.sort(key=lambda o:(o[0],o[2],o[1],o[3]))
for o in out: print('%dD z%.2f rs%-4g N%-4d %-6s %-22s %-22s room %8.1f var/N %.2e  gap/wp %6.2f  gap/EF %7.2f'%o[:11])
pickle.dump(out,open('data/var_gas.pkl','wb'))
