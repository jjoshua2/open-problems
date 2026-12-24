"""Compression maps + crowded-cluster test + kinetic split for a round file (Muse)."""
import os,sys,json,math
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
sys.path.insert(0,"/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2"); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import fcc102 as F
from refit import logabs_all, eloc_ok_all

def compression(theta,alpha,samp):
    rng=np.random.default_rng(5); flat=samp.reshape(-1,306); r=flat.reshape(-1,102,3)
    fr=r@F.AINV; fr=fr-np.floor(fr); maps=[]
    for cc in (0.98,0.9,0.7,0.5,0.3,0.14):
        maps.append((f"all x{cc}",((0.5+cc*(fr-0.5))@F.A).reshape(len(flat),-1),3*102*math.log(cc)))
    for _ in range(8):
        i,j=rng.choice(102,2,replace=False)
        df=fr[:,i]-fr[:,j]; df=df-np.round(df); d=df@F.A
        for cc in (0.5,0.1):
            y=r.copy(); y[:,i]=r[:,j]+cc*d
            maps.append((f"pair {i}->{j} x{cc}",y.reshape(len(flat),-1),3*math.log(cc)))
    la0=np.concatenate([logabs_all(theta,alpha,flat[s:s+24]) for s in range(0,len(flat),24)])
    out={}
    for name,z,logjac in maps:
        la=np.concatenate([logabs_all(theta,alpha,z[s:s+24]) for s in range(0,len(z),24)])
        B=2*(la-la0)+logjac
        out[name]=dict(B_max=float(B.max()),B_mean=float(B.mean()),frac_ge2=float(np.mean(B>=2)))
    return out

def cluster(theta,alpha,samp):
    """Tight clusters: put k electrons in a small ball, compare logabs to ordinary."""
    rng=np.random.default_rng(11); flat=samp.reshape(-1,306)[:48]
    la0=logabs_all(theta,alpha,flat)
    out={}
    for k in (3,10,30,51,102):
        for rad in (0.1,0.5,1.0):
            z=flat.copy(); r=z.reshape(-1,102,3)
            center=r[:,0:1,:].copy()
            r[:,:k,:]=center+rad*rng.standard_normal((len(flat),k,3))
            la=logabs_all(theta,alpha,z)
            out[f"k{k}_r{rad}"]=dict(logabs_max=float(la.max()),ordinary_mean=float(la0.mean()),
                                     ordinary_max=float(la0.max()),excess_max=float(la.max()-la0.max()))
    return out

if __name__=="__main__":
    d=np.load(sys.argv[1]); theta=d["theta"]; alpha=d["alpha"]; samp=d["samp"]
    res=dict(compression=compression(theta,alpha,samp[:6,:12]),
             cluster=cluster(theta,alpha,samp))
    print(json.dumps(res,indent=1))
    json.dump(res,open(sys.argv[1].replace(".npz","_checks.json"),"w"),indent=1)
