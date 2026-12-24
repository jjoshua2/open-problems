"""Paired/reweighted gain round0(packaged)->round1 on both sample sets (Muse)."""
import os,sys,json
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
sys.path.insert(0,"/home/hatch/workspace/qmbl-freefirst-upgrade/fcc102b2"); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from refit import logabs_all, eloc_ok_all
r0=np.load("round0.npz"); r1=np.load("round1.npz")
out={}
for name,src in [("from_round0",r0),("from_round1",r1)]:
    xs=src["samp"].reshape(-1,306)
    la0=np.concatenate([logabs_all(r0["theta"],r0["alpha"],xs[s:s+24]) for s in range(0,len(xs),24)])
    la1=np.concatenate([logabs_all(r1["theta"],r1["alpha"],xs[s:s+24]) for s in range(0,len(xs),24)])
    # eloc of other state
    if name=="from_round0":
        e0=src["e"]; e1,_=eloc_ok_all(r1["theta"],r1["alpha"],xs)
    else:
        e1=src["e"]; e0,_=eloc_ok_all(r0["theta"],r0["alpha"],xs)
    np.savez(f"paired_{name}.npz",la0=la0,la1=la1,e0=e0,e1=e1)
    for target,la,e in [("E0",la0,e0),("E1",la1,e1)]:
        logw=2*(la-src["samp"].reshape(-1,306)[:,0]*0)  # placeholder replaced below
    # weights relative to source state
    la_src=la0 if name=="from_round0" else la1
    res={}
    for target,la,e in [("E0",la0,e0),("E1",la1,e1)]:
        logw=2*(la-la_src); logw-=logw.max(); w=np.exp(logw)
        ess=float(w.sum()**2/np.sum(w*w)/len(w))
        E=float(np.sum(w*e)/np.sum(w)/102*1e6)
        # chain jackknife
        wc=w.reshape(24,-1); ec=e.reshape(24,-1)
        jk=[]
        for i in range(24):
            m=np.ones(24,bool); m[i]=False
            jk.append(np.sum(wc[m]*ec[m])/np.sum(wc[m])/102*1e6)
        jk=np.array(jk); se=float(np.sqrt(23/24*np.sum((jk-jk.mean())**2)))
        res[target]=dict(E_uHa=E,se_jk=se,ess=ess)
    # paired gain jackknife (same chains)
    gains=[]
    for i in range(24):
        m=np.ones(24,bool); m[i]=False
        vals={}
        for target,la,e in [("E0",la0,e0),("E1",la1,e1)]:
            logw=2*(la-la_src); logw-=logw.max(); w=np.exp(logw).reshape(24,-1); ec=e.reshape(24,-1)
            vals[target]=np.sum(w[m]*ec[m])/np.sum(w[m])/102*1e6
        gains.append(vals["E0"]-vals["E1"])
    gains=np.array(gains)
    res["gain_uHa"]=float(res["E0"]["E_uHa"]-res["E1"]["E_uHa"])
    res["gain_se_jk"]=float(np.sqrt(23/24*np.sum((gains-gains.mean())**2)))
    out[name]=res; print(name,json.dumps(res,indent=1),flush=True)
json.dump(out,open("paired.json","w"),indent=1)
