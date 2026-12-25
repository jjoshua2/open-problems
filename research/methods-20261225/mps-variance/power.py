import json,numpy as np,glob,sys
P=1.18                                              # fixed 2026-12-25 from t-J 4x4 and J1-J2 4x5 before looking at the others
def two(v,e,p): r=(v[1]/v[0])**p; return (e[1]-r*e[0])/(1-r)
def rd(fs): 
    R=[json.loads(l) for f in fs for l in open(f) if '"path"' in l]; return [(r['chi'],r['E'],r['var'],r['path']) for r in R]
sets={}
tj={'t-J 4x4':(['r_4x4.log'],-9.029868687223),'t-J 4x6':(['r_4x6.log'],-15.380635416)}
for k,(f,t) in tj.items(): sets[k]=([r for r in rd(f) if r[2]>1e-4],t)
for f in glob.glob('tp*.log'):
    for n in {r[3] for r in rd([f])}:
        R=[r for r in rd([f]) if r[3]==n]
        if R[-1][0]>=256 and not R[-1][2]>1e-9: sets[n]=(R[:-1],R[-1][1])
S={1.0:[],P:[]}
for k,(R,t) in sets.items():
    print(k,'reference',t)
    for a,b in zip(R,R[1:]):
        gap=b[1]-t; g0=a[1]-t; o=[(two((a[2],b[2]),(a[1],b[1]),p)-t)/gap for p in S]; pe=np.log(g0/gap)/np.log(a[2]/b[2]); rel=gap/abs(t)
        print(f"  chi {a[0]:4d},{b[0]:4d} relative error {rel:.1e} local exponent {pe:.2f}  left after: linear {o[0]:+.2f}  p={P} {o[1]:+.2f}")
        if rel<5e-3 and k not in('t-J 4x4','J1J2_4x5'): S[1.0].append(o[0]);S[P].append(o[1])
for p,v in S.items(): print('held out, relative error below 0.5%: p',p,'mean %.2f rms %.2f n %d'%(np.mean(v),np.sqrt(np.mean(np.square(v))),len(v)))
