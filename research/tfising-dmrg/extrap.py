# true 21x21 (and 20x20) energy estimated from E(L) = a L^2 + b L + c (+ d/L), against the listed values
import json,glob,numpy as np
own11={2:-290.4919727,2.5:-331.8347990,2.9:-372.7715494,3.1:-395.0134839,3.2:-406.3002787,3.5:-440.5805225,4:-498.6060753}
for h in (2,2.5,2.8,2.9,3,3.1,3.2,3.5,4):
    E={}
    for L in range(6,13):
        try: m=json.load(open(f'/home/claude/w/small/{L}_{h:g}/meta.json'))['sweeps']; E[L]=m[-1]['E']
        except Exception: pass
    if h in own11: E[11]=own11[h]
    if h==3: E[12]=-457.04187
    Ls=sorted(E); out=[]
    for pw,k in (((2,1,0),3),((2,1,0),4),((2,1,0,-1),4),((2,1,0,-1),5)):
        u=Ls[-k:]; 
        if len(u)<len(pw): continue
        A=np.array([[l**p for p in pw] for l in map(float,u)]); c=np.linalg.lstsq(A,np.array([E[l] for l in u]),rcond=None)[0]
        out.append(tuple(sum(ci*T**p for ci,p in zip(c,pw)) for T in (21.,20.)))
    for T,j in ((441,0),(400,1)):
        try: bar=min(r['energy'] for r in json.load(open(f'/home/claude/w/qmbl/data/TFIsing/square_{T}_O_{h:g}.json'))['rows'] if r['bound_type']=='variational')
        except FileNotFoundError: continue
        print(h,T,'listed %.4f'%bar,'listed minus estimate (total):',' '.join('%+.4f'%(bar-o[j]) for o in out),Ls)
