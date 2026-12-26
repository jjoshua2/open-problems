# SPDX-License-Identifier: Apache-2.0
"""CPU-only two-sided MALA comparison of frozen Gamma 14/30 states."""
import argparse
import ctypes as ct
from hashlib import sha256
import importlib.util
from itertools import product
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

import numpy as np
from scipy.special import erfc, ndtri
from scipy.stats import rankdata
sys.path[:0] = ["guide31", "grid"]
from stats31 import summarize, ratio_rows

OLD = Path("modes/cycle-14_30.npz")
NEW = Path("shells/star14_30.npz")
PR52 = "daa3b64b55fabe7b3d273a40d4a9e79713ee5de3986d060b5516889e69d88fb5"
HERE, WORK = Path("starpair"), Path("work/starpair")
N, H, RS = 14, 42, 30.
L = (4*np.pi*N/3)**(1/3)
K = 5.e5/(N*RS**2)
CELL = dict(model="HEG3D", lattice="sc", params=dict(N_up=7,N_dn=7,rs=30,twist="Gamma"))


def native_header():
    # gas.cpp without its old determinant, as in nodes/amplitude.py.
    s = Path("gas.cpp").read_text()
    s = s[:s.index(" for(int off:{0,u})")] + s[s.index(" if(spec){\n double a=spec[0]"):]
    s = s[:s.index(" void chain(")]+"};\n"
    s = s.replace("double L,r,k,alpha,bg;", "double L,r,k,alpha,bg,rc;")
    s = s.replace(" k=2*pi/L;", " rc=L/2; k=2*pi/L;")
    assert "rc=L/2" in s
    # Scalar field and moment derivatives. Give every OpenMP thread one row.
    a = Path("wave/layer.cpp").read_text()
    s += a[a.index("template<int D,bool tensor"):a.index('\n}\nextern "C" void layer2')]
    a = Path("shells/moments.cpp").read_text()
    s += "\nnamespace moment {\n"+a[a.index("constexpr int F="):a.index('extern "C"')].replace(
        "#pragma omp parallel for","")+"\n}\n"
    # modes/prepare.py and order/build.py specialize nodes/node.cpp identically.
    node = Path("nodes/node.cpp").read_text()
    node = node[node.index("constexpr int U="):node.index("template<int D>void runnode")]
    node = node.replace("Value<D>", "Gas<D>").replace("::Value;", "::Gas;")
    node = node.replace("U=13, Ld=52, NP=17", "U=7, Ld=42, NP=27")
    assert "using Gas<D>::Gas;" in node and "NP=27" in node
    inv = node[node.index("  double logv=0"):node.index("  if constexpr(trace){",node.index("  logv-="))]
    dressing = Path("modes/dress.h").read_text().replace("// INVERSE",inv)
    prep = Path("modes/prepare.py").read_text()
    flow = prep[prep.index("  if(c[17]||c[18])"):prep.index("  // Pair matrix'''")]
    node = node.replace("  // Pair matrix", '#include "order/quad.h"\n'+flow+dressing+"\n  // Pair matrix")
    assert node.count("order/quad.h") == 1 and "if(c[19]" in node
    return s+"\n"+node


def load_model(path):
    spec = importlib.util.spec_from_file_location("ref_"+path.stem,path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def triangles(model,p):
    # Native waves are the positive lexicographic half, stable sorted by norm.
    q=np.array([a for a in product(range(-3,4),repeat=3) if a>(0,0,0) and np.dot(a,a)<=13])
    q=q[np.argsort((q*q).sum(1),kind="stable")]
    assert len(q)<128
    index={tuple(sign*a):i+(128 if sign<0 else 0) for i,a in enumerate(q) for sign in (1,-1)}
    table=[]
    for name,spin,geometry in (("bisp",0,model._bisp8_geometry),("bisp_css",256,model._css6_geometry)):
        g,_,i,j,l,o,c=geometry(q,(q*q).sum(1))
        labels=np.array([index[tuple(a)] for a in g])
        w=p[name][o]/c[o]
        table.extend(np.c_[labels[i],labels[j]+spin,labels[l]+spin,w][w!=0])
    return np.ascontiguousarray(table,dtype=np.float64).reshape(-1,4)


class Model:
    def __init__(self):
        self.hashes={str(path):sha256(path.read_bytes()).hexdigest() for path in (
            OLD,NEW,Path("modes/state.py"),Path("shells/state3.py"),Path("order/quad.h"),
            Path("correction.h"),HERE/"paired14.cpp",Path(__file__))}
        assert self.hashes[str(OLD)] == PR52
        with np.load(OLD,allow_pickle=False) as f:
            a=dict(f)
        with np.load(NEW,allow_pickle=False) as f:
            b=dict(f)
        sizes=dict(base=36,field=57,node=23)
        for p,shape in [(a,sizes),(b,dict(sizes,node_ext=6,bisp=28,bisp_css=46,quad=4,
                                         shell_mu=2,shell_w=2,star_mu=22,star_w=22))]:
            assert p.keys()==shape.keys()
            for k,n in shape.items():
                assert p[k].shape==(n,) and p[k].dtype==np.float64 and np.isfinite(p[k]).all()
        np.testing.assert_array_equal(a["base"],b["base"])
        assert not b["node_ext"].any() and b["quad"].any() and not np.array_equal(a["node"],b["node"])
        self.diff=dict(maxNodeChange=np.max(abs(a["node"]-b["node"])),quad=b["quad"])
        self.params=np.r_[a["base"],a["node"],np.zeros(4),b["node"],b["quad"],a["field"],b["field"],
                          b["shell_w"],-b["shell_mu"]@b["shell_w"],
                          b["star_w"],-b["star_mu"]@b["star_w"]]
        m0,m1=load_model(Path("modes/state.py")),load_model(Path("shells/state3.py"))
        self.tri=triangles(m1,b)
        self.evaluators=[(m0.make(CELL),a),(m1.make(CELL),b)]
        header=native_header()
        self.hashes["native_header"]=sha256(header.encode()).hexdigest()
        with tempfile.TemporaryDirectory(dir=WORK) as tmp:
            path=Path(tmp)
            (path/"primitives.h").write_text(header)
            cmd=["g++","-O3","-march=native","-fno-math-errno","-std=c++17","-fPIC","-fopenmp",
                 "-shared","-I.","-I"+str(path),"starpair/paired14.cpp","-o",str(path/"pair.so")]
            subprocess.run(cmd,check=True)
            self.fn=ct.CDLL(str(path/"pair.so")).points14
        I,V=ct.c_int,ct.c_void_p
        self.fn.argtypes=[V,I,V,I,V,V]
        self.fn.restype=None

    def __call__(self,x):
        x=np.ascontiguousarray(x,dtype=np.float64).reshape(-1,H)
        y=np.empty((len(x),96))
        self.fn(self.params.ctypes.data,len(self.tri),self.tri.ctypes.data,len(x),
                x.ctypes.data,y.ctypes.data)
        if not np.isfinite(y).all() or not (abs(y[:,2:4])==1).all():
            raise FloatingPointError("Invalid determinant or local value")
        return y

def ewald(x):
    # Independent splitting and complete directed real and reciprocal sums.
    x=x.reshape(N,3)
    a=4.1/L
    labels=np.array(list(product(range(-2,3),repeat=3)))
    dx=x[:,None]-x[None,:]
    dx-=np.rint(dx/L)*L
    dist=np.linalg.norm(dx[:,:,None,:]+L*labels,axis=-1)
    r=dist[dist>0]
    m=np.array(list(product(range(-9,10),repeat=3)))
    q=m[(m*m).sum(1)>0]*(2*np.pi/L)
    q2=(q*q).sum(1)
    charge=np.exp(1j*(x@q.T)).sum(0)
    V=.5*np.sum(erfc(a*r)/r)+2*np.pi/L**3*np.sum(np.exp(-q2/(4*a*a))*abs(charge)**2/q2)
    V-=N*a/np.sqrt(np.pi)+N*N*np.pi/(2*a*a*L**3)
    return V*1.e6/(N*RS)


def validate(model):
    rng=np.random.default_rng(17000019)
    x=rng.uniform(-L/2,L/2,(12,H))
    y=model(x)
    # Deterministic derivative probes away from poles. Production has no filtering.
    idx=np.argsort(abs(y[:,12:]).max(1))[:3]
    x=x[idx]
    y=y[idx]
    e=np.max(abs(y[:,11]-np.array([ewald(v) for v in x])))
    assert e<2.e-6,e
    d=x.reshape(-1,N,3)
    perm=d.copy()
    perm[:,[0,6]]=d[:,[6,0]]
    wrapped=d.copy()
    wrapped[:,9]+=L*np.array([1,-1,2])
    shift=d+np.array([.33,.52,-.8])
    errors={}
    for key,z,sign in [("exchange",perm,-1),("wrap",wrapped,1),("translation",shift,1)]:
        b=model(z)
        np.testing.assert_array_equal(b[:,2:4],sign*y[:,2:4])
        errors[key]=np.max(abs(b[:,:2]-y[:,:2]))
        assert errors[key]<2.e-8
    ref=[]
    for j,(fn,p) in enumerate(model.evaluators):
        rows=np.array([fn(p,RS*v) for v in x])
        np.testing.assert_array_equal(rows[:,0],y[:,j+2])
        delta=np.max(abs(rows[:,1]-y[:,j]))
        h=2.e-5
        v=rng.normal(size=H)
        v/=np.linalg.norm(v)
        fd=(fn(p,RS*(x[0]+h*v))[1]-fn(p,RS*(x[0]-h*v))[1])/(2*h)
        ge=abs(fd-y[0,12+j*H:12+(j+1)*H]@v)
        assert delta<1.e-7 and ge<1.e-5,(delta,ge)
        ref.append(dict(log=delta,gradient=ge))
    def trace(x,z,h):
        both=model(np.vstack([x+h*np.eye(H),x-h*np.eye(H)]))
        np.testing.assert_equal(np.all(both[:,2:4]==z[None,2:4]),True)
        ratio=both[:,:2]-z[:2]
        ratio[:,1]-=both[:,9]-z[9]  # remove u to test Q
        return -K*np.expm1(ratio).sum(0)/h**2
    err=[]
    for v,z in zip(x,y):
        fd=(4*trace(v,z,2.5e-4)-trace(v,z,5.e-4))/3
        err.append(abs(fd-[z[4],z[5]-z[10]]))
    assert np.max(err)<.025,err
    return dict(python=ref,ewald=e,symmetries=errors,kinetic=np.max(err,axis=0))


def terms(y,c):
    # M=P^2+exp(-2c)S^2. Evaluate both responsibilities without subtracting from one.
    d=y[:,1]-y[:,0]-c
    offset=.5*np.logaddexp(0.,2*d)
    w=np.exp(-2*offset)
    v=np.exp(2*(d-offset))
    return y[:,0]+offset, w, v


def save(path,data):
    text=json.dumps(data,allow_nan=False,indent=1,default=lambda v:v.tolist())+"\n"
    with tempfile.NamedTemporaryFile(dir=path.parent) as tmp:
        tmp.write(text.encode())
        tmp.flush()
        os.link(tmp.name,path)


def motion(model,a):
    m=a.chains
    streams=np.random.SeedSequence(a.seed).spawn(2)
    rng=np.random.Generator(np.random.Philox(streams[0]))
    # One fixed offset chosen from independent, unretained positions.
    pilot=model(rng.uniform(-.5*L,.5*L,(32,H)))
    c=float(np.median(pilot[:,1]-pilot[:,0]))
    rng=np.random.Generator(np.random.Philox(streams[1]))
    scale=np.where(np.arange(m)%2==0,1.,.14)
    X=rng.uniform(-.5,.5,(m,H))*L*scale[:,None]
    z=model(X)
    l,u,v=terms(z,c)
    initial=l.copy()
    hit=np.zeros((m,2))
    rows=np.empty((m,a.count,18))
    points=[]
    # Keep unwrapped Gaussian displacements for the Metropolis ratio, then
    # wrap only for evaluation. This pairs each forward image with its reverse.
    def drift(z,u,v,step):
        g=u[:,None]*z[:,12:54]+v[:,None]*z[:,54:]
        return np.clip(step*g,-1.5,1.5)
    tick=time.monotonic()
    for i in range(-a.burn,a.count*a.thin):
        step=a.step*rng.uniform(.82,1.18,(m,1))
        noise=rng.standard_normal(X.shape)
        dx=noise+drift(z,u,v,step)
        Y=X+step*dx
        Y-=L*np.rint(Y/L)
        q=model(Y)
        ll,uu,vv=terms(q,c)
        rev=dx+drift(q,uu,vv,step)
        lr=2*(ll-l)+.5*((noise**2-rev**2).sum(1))
        take=np.log(rng.random(m))<lr
        for dst,src in ((X,Y),(z,q),(l,ll),(u,uu),(v,vv)):
            dst[take]=src[take]
        hit[:,int(i>=0)]+=take
        if i+1 in (0,256*a.thin) or (i+1)%(a.thin*4096)==0:
            print("step",i+1,"sec",round(time.monotonic()-tick,2),
                  "accept",round(hit.sum()/((a.burn+i+1)*m),4),flush=True)
        if i<0 or (i+1)%a.thin:
            continue
        t=i//a.thin
        if t in (0,a.count//2,a.count-1):
            points.append(X.copy())
        dist=X.reshape(m,N,3)
        a1,b1=np.triu_indices(N,1)
        d=dist[:,a1]-dist[:,b1]
        d-=L*np.rint(d/L)
        minr=np.sqrt(np.min((d*d).sum(2),axis=1))
        rho=np.abs(np.exp(2j*np.pi*dist/L).sum(1))**2
        rows[:,t]=np.c_[z[:,:12],l,u,v,minr,rho.mean(1)/N,take]
    return c,rows,np.stack(points),dict(initial=initial,accept=hit/[a.burn,a.count*a.thin],
               seconds=time.monotonic()-tick)


def split_rhat(x):
    m,t=x.shape
    z=x.reshape(2*m,t//2)
    def norm(y):
        g=ndtri((rankdata(y).reshape(y.shape)-.375)/(y.size+.25))
        W=g.var(1,ddof=1).mean()
        return np.sqrt(1-1/g.shape[1]+g.mean(1).var(ddof=1)/W) if W>0 else None
    return dict(rank=norm(z),folded=norm(abs(z-np.median(z))))


def report(y):
    _,_,p,q,tp,ts,bp,bs,cross,_,_,V,l,w,v,mind,power,_=y.transpose(2,0,1)
    signed=p*q*np.sqrt(w*v)
    ep=V+tp
    es=V+ts
    np.testing.assert_allclose(w+v,1.,rtol=0,atol=1.e-12)
    one=np.ones_like(w)
    items={key:ratio_rows(z,weight) for key,z,weight in [
        ("PR52",ep,w),("star",es,v),("cross",cross,signed),
        ("balancePR52",bp,w),("balanceStar",bs,v),("overlapNumerator",signed,one),
        ("logMixture",l,one),("charge",power,one),("massStar",v,one)]}
    forms={k:{k:1} for k in items}
    forms.update(raw={"PR52":1,"star":-1},gain={"PR52":1,"star":-1,"cross":-1})
    result=summarize(items,forms)
    # The primary gain uses all three normalized signed sums in the same deletion.
    result["mixing"]={k:split_rhat(a) for k,a in dict(log=l,charge=power,massStar=v,
                                                      PR52=ep,star=es).items()}
    result["signDisagreements"]=int(np.count_nonzero(p!=q))
    result["bothSigns"]=[int((s<0).sum()) for s in (p,q)]
    result["changes"]=(np.diff(l,axis=1)!=0).sum(1)
    result["minPairBohr"]=RS*mind.min(1)
    result["overlap"]=signed.mean()/np.sqrt(w.mean()*v.mean())
    result["kineticTails"]={k:np.quantile(abs(a),[.99,.999,1]) for k,a in
                            dict(pr52=w*bp/w.mean(),star=v*bs/v.mean()).items()}
    result["nominalEffective"]=w.size/result["stats"]["gain"]["tau"]
    return result

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("name",help="New output stem")
    cli.add_argument("--seed",type=int,required=True)
    cli.add_argument("--chains",type=int,default=32)
    cli.add_argument("--burn",type=int,default=1536)
    cli.add_argument("--count",type=int,default=8192)
    cli.add_argument("--thin",type=int,default=4)
    cli.add_argument("--step",type=float,default=.215)
    cli.add_argument("--check",action="store_true",help="Compile and check only")
    a=cli.parse_args()
    if not __debug__ or a.chains<8 or a.chains%2 or a.count<32 or a.count%4:
        cli.error("Use even chains >=8, count divisible by four >=32 and enable assertions")
    if not a.name.isidentifier() or a.seed<0 or min(a.burn,a.thin,a.step)<=0:
        cli.error("Use an identifier, nonnegative seed and positive run parameters")
    start=time.monotonic()
    WORK.mkdir(exist_ok=True,parents=True)
    dest=HERE/"data"
    dest.mkdir(exist_ok=True)
    path=dest/(a.name+".json")
    raw=WORK/(a.name+".npz")
    if path.exists() or raw.exists():
        raise FileExistsError(a.name)
    model=Model()
    test=validate(model)
    print("validation",test,flush=True)
    result=dict(args=vars(a),stateDiff=model.diff,sha256=model.hashes,errors=test,
                omp=os.environ.get("OMP_NUM_THREADS"),setupSeconds=time.monotonic()-start)
    if not a.check:
        offset,y,x,meta=motion(model,a)
        # Keep the rows even if a later diagnostic fails.
        with raw.open("xb") as f:
            np.savez(f,rows=y,probes=x,offset=offset,seed=a.seed)
        result.update(report(y))
        result.update(offset=offset,run=meta,rowsSHA256=sha256(y.data).hexdigest())
        result["ESSperSamplingSecond"]=result["nominalEffective"]/meta["seconds"]
        for name in ("PR52","star","cross","raw","gain","balancePR52","balanceStar"):
            z=result["stats"][name]
            print(name,"estimate/chain",z["value"],"maxBlock",max(z["blocks"].values()),flush=True)
    result.update(seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    save(path,result)


if __name__=="__main__":
    main()
