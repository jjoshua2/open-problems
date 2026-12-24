import numpy as np, json
rng=np.random.default_rng(20261224)
def F(t,n):
    if abs(t)<1e-12: return 1.0
    return (np.sin(np.pi*t)/(n*np.sin(np.pi*t/n)))**2
res={}
for n in [6,8,12,16]:
    N=n*n; a=1.0; L=n*a; sig=0.15*a
    sites=np.array([(i*a,j*a) for i in range(n) for j in range(n)],float)
    out={}
    for name,gen in [("crystal",lambda m: sites[None]+rng.normal(0,sig,(m,N,2))),
                     ("fluid",lambda m: rng.uniform(0,L,(m,N,2)))]:
        # 64 batches x 256 configs, same samples all twists
        vals={t:[] for t in [0,0.125,0.25,0.375,0.5]}
        aniso=[]
        for b in range(64):
            x=gen(256)
            for t in vals:
                kx=2*np.pi*(n+t)/L  # nearest allowed to Gx=2pi/a, twist offset t
                S=np.abs(np.exp(1j*kx*x[:,:,0]).sum(1))**2/N
                vals[t].append(S.mean())
            # fake anisotropy: twist (0.5,0) Gx vs Gy
            kx=2*np.pi*(n+0.5)/L; ky=2*np.pi*n/L
            Sx=np.abs(np.exp(1j*kx*x[:,:,0]).sum(1))**2/N
            Sy=np.abs(np.exp(1j*ky*x[:,:,1]).sum(1))**2/N
            aniso.append((Sx.mean(),Sy.mean(),Sx.mean()/Sy.mean()))
        out[name]={str(t):[float(np.mean(v)),float(np.std(v,ddof=1)/8)] for t,v in vals.items()}
        an=np.array(aniso); out[name+"_aniso"]=[float(an[:,2].mean()),float(an[:,2].std(ddof=1)/8)]
    out["F_analytic"]={str(t):float(F(t,n)) for t in [0,0.125,0.25,0.375,0.5]}
    out["debye_waller"]=float(np.exp(-(2*np.pi)**2*sig**2))
    out["twist_avg_F"]=float(np.mean([F(t,n) for t in np.linspace(-0.5,0.5,20001)]))
    res[str(N)]=out
    print(N, "DW",round(out["debye_waller"],4),"F.5",round(F(0.5,n),4),"twistavgF",round(out["twist_avg_F"],4),
          "cryst S0",np.round(out["crystal"]["0"],2),"S.5",np.round(out["crystal"]["0.5"],2),
          "fluid S0",np.round(out["fluid"]["0"],3),"aniso",np.round(out["crystal_aniso"],3))
json.dump(res,open("/home/hatch/workspace/qmbl-o38-twist/results.json","w"),indent=1)
