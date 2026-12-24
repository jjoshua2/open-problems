import numpy as np, json
rng=np.random.default_rng(20261224)
# Axis angles theta in [0,pi), order vector q_i=(cos2t,sin2t). Ring coupling -J sum q_i.q_{i+1}, field -h sum q_i.x
# MC single-site proposals, many chains vectorized over chains/sites sequential site loop
def run(N,J,h,chains=32,sweeps=1500,burn=500):
    th=rng.random((chains,N))*np.pi
    def q(t): return np.stack([np.cos(2*t),np.sin(2*t)],-1)
    samples=[]
    for s in range(sweeps):
        for i in range(N):
            old=th[:,i].copy(); new=old+rng.normal(0,0.5,chains)
            qo, qn = q(old), q(new)
            neigh=q(th[:,i-1])+q(th[:,(i+1)%N])
            dE=-J*np.sum((qn-qo)*neigh,1)-h*(qn[:,0]-qo[:,0])
            acc=rng.random(chains)<np.exp(-dE)
            th[acc,i]=new[acc]%np.pi
        if s>=burn and s%10==0:
            qq=q(th); samples.append(qq.copy())
    S=np.array(samples) # T,chains,N,2
    Q=S.mean(2) # T,chains,2
    # chain means for SE
    cm=Q.mean(0)
    Qx, Qy = cm[:,0].mean(), cm[:,1].mean()
    se=lambda x: x.std(ddof=1)/np.sqrt(len(x))
    # connected distant correlation: pairs distance N//2, subtract product of means (global)
    A=S[:,:,:N//2]; B=S[:,:,N//2:]
    raw=np.sum(A*B,-1).mean()
    conn=raw-(Qx**2+Qy**2)
    # chain-wise conn approx
    raw_c=np.sum(A*B,-1).mean(axis=(0,2)); conn_c=raw_c-(cm[:,0]**2+cm[:,1]**2)
    return dict(N=N,J=J,h=h,Qx=float(Qx),Qx_se=float(se(cm[:,0])),Qy=float(Qy),raw=float(raw),conn=float(conn),conn_se=float(se(conn_c)),absQ=float(np.hypot(Qx,Qy)))
res=[]
for N in [16,64]:
 for J in [0.0,0.3,1.5]:
  for h in [0.0,0.01,0.03,0.1]:
    r=run(N,J,h); res.append(r); print(r)
json.dump(res,open('/home/hatch/workspace/qmbl-o06-nematic/results.json','w'),indent=1)
# susceptibility from Qx(h) slope h<=0.03, intercept fit
for N in [16,64]:
 for J in [0.0,0.3,1.5]:
  pts=[r for r in res if r['N']==N and r['J']==J and r['h']<=0.03]
  x=np.array([p['h'] for p in pts]); y=np.array([p['Qx'] for p in pts])
  A=np.polyfit(x,y,1); print(f"fit N={N} J={J} slope={A[0]:.3f} intercept={A[1]:.4f} Qx0={pts[0]['Qx']:.4f}+-{pts[0]['Qx_se']:.4f} conn0={pts[0]['conn']:.4f}+-{pts[0]['conn_se']:.4f} raw0={pts[0]['raw']:.4f}")
