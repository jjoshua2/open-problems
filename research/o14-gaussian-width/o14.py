import numpy as np, json, itertools, math
def S0(q):
    x=q/(2*math.sqrt(2))
    if x>=1: return 1.0
    return (2/math.pi)*(math.asin(x)+x*math.sqrt(1-x*x))
def v_rpa(q,rs):
    s=S0(q); return math.sqrt(1/s**2+8*rs/q**3)
def shells(b,N,rs,weight='q2'):
    # integer vectors, one per +- pair: canonical half-plane
    vecs=[]
    R=12
    for i in range(-R,R+1):
        for j in range(-R,R+1):
            if i==0 and j==0: continue
            if i<0 or (i==0 and j<0): continue
            vecs.append((i,j))
    rows=[]
    for i,j in vecs:
        qi2=i*i+j*j; t=qi2/(4*b)
        if t>6: continue
        q=2*math.pi*math.sqrt(qi2)/math.sqrt(math.pi*N)  # k*rs
        v=v_rpa(q,rs)
        astar=(v-1)*t/8.0
        w=math.exp(-2*t)*(q*q if weight=='q2' else 1.0)
        rows.append((w,astar,q,t,v))
    w=np.array([r[0] for r in rows]); a=np.array([r[1] for r in rows])
    return float((w*a).sum()/w.sum()), rows

print("width/rs b=1:", {N:round(math.sqrt(N/(4*math.pi)),3) for N in [26,37,58,74,90,114]})
print("q_char b=N/26",4*math.sqrt(math.pi/26))
results={}
for weight in ['q2','flat']:
    print("weight",weight)
    base,_=shells(1,26,50,weight)
    for N in [26,42,58,74,90,114]:
        for rs in [10,20,30,50,75,100]:
            ao,_=shells(N/26,N,rs,weight)   # b proportional N
            apred=1.1156349583*math.sqrt(rs/50)  # normalized? compare ratio ao/base
            # capture using alpha_pred scaled so at 26/50 pred=ao(base) i.e. pred=base*sqrt(rs/50)
            pred=base*math.sqrt(rs/50)
            capture=1-(pred-ao)**2/ao**2
            results[f"{weight}_{N}_{rs}"]={"alpha_opt_model":ao,"alpha_opt_ratio_vs_26_50":ao/base,"sqrt_rs_pred_ratio":math.sqrt(rs/50),"capture":capture}
            if rs in (10,30,50,100):
                print(N,rs,f"ao/base={ao/base:.3f} sqrt={math.sqrt(rs/50):.3f} capture={capture:.3f}")
    print("b=1 (box units) alpha_opt ratio vs base, rs50:")
    for N in [26,42,58,74,90,114]:
        ao,_=shells(1,N,50,weight); print(N,round(ao/base,3))
# S-rule coefficient at q_char
qc=4*math.sqrt(math.pi/26)
for rs in [10,20,30,50,75,100]:
    v=v_rpa(qc,rs); print(f"rs{rs} S_RPA(qc)={1/v:.4f} 1-1/S={1-v:.2f} alpha_char={(v-1)/8:.3f}")
json.dump(results,open('/home/hatch/workspace/qmbl-o14-gaussian/results.json','w'),indent=1)

print("constant alpha capture if b=1, rs50, q2 weight:")
base,_=shells(1,26,50,'q2')
for N in [42,58,74,90,114]:
    ao,_=shells(1,N,50,'q2'); print(N, round(1-(base-ao)**2/ao**2,3))
