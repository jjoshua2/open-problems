"""Referee program 1: recompute cl, G, K(0), L^(0), T_per(0), T_F and every floor from the certificate decimals only.
mpmath with 60 digits; cells built from the benchmark's own unit vectors (verifier/qrec_verify/continuum.py).
usage: python3 ref_floors.py   -> prints table, writes ref_floors.csv (instance, my floor, listed floor, difference)"""
import json,csv,glob,os,re,itertools
from decimal import Decimal,ROUND_FLOOR
import mpmath as mp
mp.mp.dps=60
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
pi=mp.pi
UNIT={"sc":[[1,0,0],[0,1,0],[0,0,1]],"bcc":[[-.5,.5,.5],[.5,-.5,.5],[.5,.5,-.5]],"fcc":[[0,.5,.5],[.5,0,.5],[.5,.5,0]],
      "rect-3x3x2":[[3,0,0],[0,3,0],[0,0,2]],"square":[[1,0],[0,1]],"triangular":[[1,0],[mp.mpf(1)/2,mp.sqrt(3)/2]]}
def load(path):
    """decimals of the file -> mpf (via the shortest repr, i.e. the printed decimals); f(0)=1 enforced on the largest |p|"""
    txt=json.load(open(path),parse_float=lambda s:mp.mpf(s))
    c={k:(v if not isinstance(v,list) else list(v)) for k,v in txt.items()}
    p=c["p"]; j=max(range(len(p)),key=lambda i:abs(p[i])); c["dp"]=1-sum(p); p[j]=p[j]+c["dp"]
    assert abs(sum(p)-1)<mp.mpf(10)**-50
    return c
def consts3(c):
    n=3/(4*pi); a,b,p,o=c["a"],c["b"],c["p"],c["o"]
    w0=mp.fsum(p[i]*p[j]*2*mp.sqrt(a[i]*a[j]/(a[i]+a[j])/pi) for i in range(len(a)) for j in range(len(a)))
    D0=2*pi*mp.fsum(x/y for x,y in zip(p,a)); L0=mp.sqrt(4*pi)*mp.fsum(o)
    K0=mp.fsum(o[i]*o[j]*(b[i]*b[j]/(b[i]+b[j])/pi)**mp.mpf(1.5) for i in range(len(b)) for j in range(len(b)))
    return dict(n=n,w0=w0,D0=D0,L0=L0,K0=K0,cl=-w0/2-n*D0/2,G=n*L0/2)
def consts2(c):
    n=1/pi; a,b,p,o=c["a"],c["b"],c["p"],c["o"]
    w0=mp.fsum(p[i]*p[j]*2*mp.sqrt(a[i]*a[j]/(a[i]+a[j])/pi) for i in range(len(a)) for j in range(len(a)))
    D0=2*mp.sqrt(pi)*mp.fsum(p[i]*p[j]/mp.sqrt(a[i]*a[j]/(a[i]+a[j])) for i in range(len(a)) for j in range(len(a)))
    K0=mp.fsum(o[i]*o[j]*(b[i]*b[j]/(b[i]+b[j])/pi) for i in range(len(b)) for j in range(len(b)))
    return dict(n=n,w0=w0,D0=D0,K0=K0,cl=-w0/2-n*D0/2,T0=mp.fsum(c["t"]))
def cell(lat,N,dim):
    """rows = periods for rs = 1"""
    A=mp.matrix(UNIT[lat]); om=N*(4*pi/3 if dim==3 else pi); s=(om/abs(mp.det(A)))**(mp.mpf(1)/dim)
    return A*s,om
def TF(A,ups,dns,dim):
    """kinetic energy of the filled sea at Gamma, rs=1: enumerate k = m.B, B rows 2 pi inv(A)^T"""
    B=2*pi*(A**-1).T; M=9 if dim==3 else 14
    Bf=[[float(B[i,j]) for j in range(dim)] for i in range(dim)]
    ks=[]
    for m in itertools.product(range(-M,M+1),repeat=dim):
        ks.append((sum(sum(m[i]*Bf[i][j] for i in range(dim))**2 for j in range(dim)),m))
    ks.sort(key=lambda t:t[0]); need=max(ups,dns)
    # the box of m must contain the ball that was used
    kmax=ks[need-1][0]**.5; Af=[[float(A[i,j]) for j in range(dim)] for i in range(dim)]
    assert all(kmax*sum(x*x for x in Af[i])**.5/(2*3.14159265)<M for i in range(dim))
    def k2(m): return sum(mp.fsum(m[i]*B[i,j] for i in range(dim))**2 for j in range(dim))
    e=[k2(m) for _,m in ks[:need]]
    return (mp.fsum(e[:ups])+mp.fsum(e[:dns]))/2
def Tper(c,A):
    s=mp.mpf(0)
    for i in range(-9,10):
        for j in range(-9,10):
            R2=(i*A[0,0]+j*A[1,0])**2+(i*A[0,1]+j*A[1,1])**2
            s+=mp.fsum(t*d/pi*mp.exp(-d*R2) for t,d in zip(c["t"],c["d"]))
    return s
def rounddown(x,dig):
    return Decimal(mp.nstr(x,40)).quantize(Decimal(1).scaleb(-dig),rounding=ROUND_FLOOR)
def main():
    out=[]
    for dim,cdir,fn,dig in ((3,"certs","floors.csv",8),(2,"certs2d","floors2d.csv",7)):
        C={}
        for f in sorted(glob.glob(os.path.join(ROOT,cdir,"rs*.json")),key=lambda s:float(re.search(r"rs([\d.]+)\.json",s).group(1))):
            c=load(f); k=consts3(c) if dim==3 else consts2(c); C[os.path.basename(f)[:-5]]=(c,k)
            if dim==3: print(os.path.basename(f),"dp=%s"%mp.nstr(c["dp"],3),"eps",c["eps"],"K(0)-1=%s"%mp.nstr(k["K0"]-1,4),"L^(0)=%s"%mp.nstr(k["L0"],8),"cl=%s"%mp.nstr(k["cl"],12),"G=%s"%mp.nstr(k["G"],12),"J=%s"%mp.nstr(k["cl"]+c["eps"]*k["G"],12), "d(cl)=%s d(G)=%s"%(mp.nstr(k["cl"]-c["cl"],2),mp.nstr(k["G"]-c["G"],2)))
            else: print(os.path.basename(f),"dp=%s"%mp.nstr(c["dp"],3),"eps",c["eps"],"K(0)-1=%s"%mp.nstr(k["K0"]-1,4),"T0=%s"%mp.nstr(k["T0"],8),"cl=%s"%mp.nstr(k["cl"],12),"T(0)=%s"%mp.nstr(mp.fsum(t*d/pi for t,d in zip(c["t"],c["d"])),10),"J(inf)=%s"%mp.nstr(k["cl"]+c["eps"]/2*(k["n"]*k["T0"]-mp.fsum(t*d/pi for t,d in zip(c["t"],c["d"]))),12))
        cache={}
        for r in csv.DictReader(open(os.path.join(ROOT,fn))):
            m=re.match(r"HEG(\d)D/([^_]+)_(\d+)_P_(\d+)_(\d+)_([\d.]+)$",r["instance"]); d_,lat,N,u,v,rs=m.groups()
            assert int(d_)==dim; N,u,v=int(N),int(u),int(v); assert u+v==N; rsm=mp.mpf(rs)
            key=(lat,N,u,v)
            if key not in cache:
                A,om=cell(lat,N,dim); assert abs(abs(mp.det(A))-om)<mp.mpf(10)**-40; cache[key]=(A,TF(A,u,v,dim))
            A,tf=cache[key]; best=None; vals={}
            for name,(c,k) in C.items():
                x=c["eps"]**2*rsm
                if x>1: continue
                if dim==3: e=(k["cl"]+c["eps"]*(1-mp.mpf(1)/N)*k["G"])/rsm
                else:
                    kk=(lat,N,name)
                    if kk not in cache: cache[kk]=Tper(c,A)
                    e=(k["cl"]+c["eps"]/2*(k["n"]*k["T0"]-cache[kk]))/rsm
                e0=e; e+=(1-x)*tf/rsm**2/N; vals[name]=(e,e0,x)
            name=max(vals,key=lambda s:vals[s][0]); mine=rounddown(vals[name][0],dig); listed=Decimal(r["floor"])
            withc=rounddown(vals[r["certificate"]][0],dig); noTF=rounddown(vals[r["certificate"]][1],dig)
            out.append([r["instance"],str(mine),name,str(withc),str(noTF),r["floor"],r["certificate"],mp.nstr(tf/N/rsm**2,10),r["best_energy"],r["registered"]])
    w=csv.writer(open(os.path.join(ROOT,"breaker","ref_floors.csv"),"w")); w.writerow("instance,my_best,my_cert,my_floor_same_cert,same_cert_without_TF,listed,listed_cert,TF_per_electron,best_energy,registered".split(",")); w.writerows(out)
    bad=[o for o in out if Decimal(o[5])>Decimal(o[3])]; print("rows",len(out),"listed above mine (same certificate):",len(bad))
    for o in bad: print("  ",o)
    dd=[o for o in out if Decimal(o[5])!=Decimal(o[3])]; print("rows where listed differs from mine:",len(dd))
    for o in dd[:200]: print("  ",o)
    print("floor above best energy:",[o[0] for o in out if float(o[5])>float(o[8])]," not better than registered:",[o[0] for o in out if o[9] and float(o[5])<=float(o[9])])
main()
