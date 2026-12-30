"""Archive numerical directions and independently check their projected Hamiltonian."""
from core import *
import base64,subprocess
d=np.load("coef/direction.npz")
assert d.files and set(d.files)=={"center","c0","T2","old","coef","names","hh","nn"}
c=d["coef"]
assert np.isfinite(c).all() and len(c)==len(T)
assert np.max(abs(np.sum(c*c,axis=0)/d["nn"]-1))<1e-10
assert np.allclose(c[:,0],-c[:,1],atol=1e-14)
assert np.allclose(c[:,0],c[:,2]+c[:,3],atol=1e-14)
assert json.loads(Path("coef/result.json").read_text())["sha256"]==digest
assert json.loads(Path("diag/result.json").read_text())["sha256"]==digest
if not hub:
    # Independent determinant conventions and Hamiltonian from the earlier study.
    js=Path('../blind-triples/gas.js').read_text()
    patch=Path('expose.js').read_text()
    assert js.count('return {screened,dim,N,R,cut')==1
    js=js.replace('return {screened,dim,N,R,cut',patch+'\n  return {cross,screened,dim,N,R,cut')
    js=js.split('if(typeof module!==')[0]
    Path("replay.cjs").write_text(js+'\nconst args=JSON.parse(require("node:fs").readFileSync("rows.json")); console.log(JSON.stringify(build(...args.spec).cross(args)));\n')
    Path("rows.json").write_text(json.dumps(dict(spec=[dim,N,12,8 if dim==2 else 4],rs=rs,states0=T,amp=c.tolist())))
    calc=np.array(json.loads(subprocess.check_output(["node","replay.cjs"])))
    diff=np.max(abs(calc[:,0]/d["nn"]-1))
    assert diff<1e-9,diff
    replay=calc[:,1]
else:
    # Independently use unsorted orbital substitutions rather than sorted bit sets.
    ref=[(s,k) for s in [0,1] for k in occ]
    cols=[]
    for z in T:
        row=ref.copy()
        for s in [0,1]:
            for i,p in z[s]:row[ref.index((s,i))]=(s,p)
        cols.append(row)
    Sl=[set(r) for r in cols]
    hc=np.zeros_like(c)
    for r,R in enumerate(cols):
        hc[r]+=c[r]*(sum(kinetic(k) for s,k in R)+8*n*n/64)
        for j in range(r):
            new=Sl[j]-Sl[r]
            if len(new)!=2 or len({x[0] for x in new})!=2:continue
            col=R.copy()
            for s,k in Sl[r]-Sl[j]:
                col[R.index((s,k))]=next(t for t in new if t[0]==s)
            sign=parity(col)*parity(cols[j])
            hc[r]+=c[j]*(sign*8/64)
            hc[j]+=c[r]*(sign*8/64)
    replay=np.sum(c*hc,axis=0)/64
err=float(max(abs(replay-d["hh"])/d["nn"]))
print("CHECKED",job,err)
assert err<1e-9
print("CONNECTED",hashlib.sha256(c[:,[3]].tobytes()).hexdigest())
for folder in ("coef","diag"):
    src=Path(folder)/"direction.npz"
    a=np.load(src)
    assert all(np.isfinite(a[k]).all() for k in a.files if k!="names")
    if folder=="diag":assert set(a.files)=={"ks","terms","center","t2"}
    raw=src.read_bytes()
    assert len(raw)<100000
    print("ARRAY",folder,len(raw),hashlib.sha256(raw).hexdigest(),hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest())
    for k in range(0,len(raw),2400):
        print("DATA",folder,k,base64.b64encode(raw[k:k+2400]).decode())
