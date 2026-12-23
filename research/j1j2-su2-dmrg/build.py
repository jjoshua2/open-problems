"""Build the verifier's MPS file from the packed multiplet blocks. Needs only numpy and h5py (3.16.0, as the verifier).
python build.py PACKED_DIR OUT.h5 [EXPECTED_SHA256]"""
import sys,os,json,time,hashlib,numpy as np,h5py
from math import sqrt
from functools import lru_cache
src,fout=sys.argv[1:3]; want=sys.argv[3] if len(sys.argv)>3 else None
M=json.load(open(f'{src}/meta.json')); N,Lx,Ly,J2,E=M['N'],M['Lx'],M['Ly'],M['J2'],float.fromhex(M['energy'])
blocks=[[] for _ in range(N)]
for p in range(M['parts']):
    z=np.load(f'{src}/part{p}.npz')
    for key in z.files:
        k,n,a,ja,c,jc=map(int,key.split('_')); blocks[k].append((n,(a,ja),(c,jc),z[key]))
blocks=[[b[1:] for b in sorted(B,key=lambda b:b[0])] for B in blocks]
@lru_cache(None)
def cg(j1,m1,m2,J):   # <j1 m1; 1/2 m2 | J m1+m2>, doubled arguments
    M=m1+m2
    if abs(M)>J: return 0.
    a=j1/2; m=M/2
    if J==j1+1: return sqrt((a+.5+(m if m2>0 else -m))/(2*a+1))
    return (-1 if m2>0 else 1)*sqrt((a+.5+(-m if m2>0 else m))/(2*a+1))
order=[ (k//Ly)*Ly+(k%Ly if (k//Ly)%2==0 else Ly-1-k%Ly) for k in range(N)]
t0=time.time(); left={(0,0):(0,1)}; chil=1; tmp=fout+'.tmp'; dims=[]
with h5py.File(tmp,'w') as h:
    h.attrs.update(format='qmbl-mps',format_version=1,local_basis='spin-half',n_sites=N,instance_id=f'J1J2/square_{N}_O_{J2:g}',energy=E,producer='block2 (SU(2) DMRG), expanded with Clebsch-Gordan coefficients')
    h['site_order']=np.array(order,dtype=np.int64); g=h.create_group('tensors')
    for k,_ in enumerate(blocks):
        blk=blocks[k]
        sizes={}
        for a,c,r in blk: assert sizes.setdefault(c,r.shape[1])==r.shape[1]
        right={}; o=0
        for c in sorted(sizes): right[c]=(o,sizes[c]); o+=sizes[c]*(c[1]+1)
        A=np.zeros((chil,2,o))
        for a,c,r in blk:
            la,na=left[a]; lc,nc=right[c]; assert r.shape==(na,nc),(k,a,c,r.shape)
            for u,m1 in enumerate(range(-a[1],a[1]+1,2)):
                for s,m2 in ((0,1),(1,-1)):
                    v=cg(a[1],m1,m2,c[1])
                    if v: A[la+u*na:la+(u+1)*na,s,lc+((m1+m2+c[1])//2)*nc:lc+((m1+m2+c[1])//2+1)*nc]=v*r
        g.create_dataset(str(k),data=A,chunks=(min(256,A.shape[0]),2,min(256,A.shape[2])),compression='gzip',compression_opts=4,shuffle=True)
        dims.append(o); left,chil=right,o
os.replace(tmp,fout)
h=hashlib.sha256()
with open(fout,'rb') as f:
    while c:=f.read(1<<24): h.update(c)
print(fout,f'{os.path.getsize(fout)/1e6:.1f} MB, largest bond {max(dims)}, sha256',h.hexdigest(),f'{time.time()-t0:.0f} s')
if want and want!=h.hexdigest(): sys.exit('The file differs from the scored one. Use the verifier environment (h5py 3.16.0).')
