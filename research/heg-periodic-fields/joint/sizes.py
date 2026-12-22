"""First-principles exchange quadrupole for commensurate half-twisted triangular cells."""
from field import *
def shell(m):
    n=m*m;L=np.sqrt(2*n*np.pi/np.sqrt(3))*np.array([[1.,0],[.5,np.sqrt(.75)]])
    recip=2*np.pi*np.linalg.inv(L.T)
    q=np.array(list(product(range(m),range(-m,m+1))))+[.5,0]
    v=q@recip;u=(q[:,0]**2+q[:,1]**2-q[:,0]*q[:,1])
    ix=np.argsort(u,kind='stable');k=n//4
    cut=u[ix[k-1]];filled=ix[u[ix]<cut];last=ix[u[ix]==cut]
    from itertools import combinations
    def fieldmom(w):
        d=w[:,None]-w[None];k=np.linalg.norm(d,axis=2)
        # Integral of r^m(1-r^2/R^2)^p exp(i m theta) over the disk.
        from scipy.special import jv
        R=3.6;p=3;peak=R*.5
        z=R*k;v=np.where(z==0.,1.,z)
        integ=2**p*6*R**4*jv(6,z)/v**4/(peak**2*.75**3)
        return 2*np.pi*(integ*np.exp(2j*(np.arctan2(d[:,:,1],d[:,:,0])+np.pi/6))).sum()/(n*np.linalg.det(L))
    a=[]
    for occ in combinations(last,k-len(filled)):
        w=v[np.r_[filled,list(occ)].astype(int)]
        y=fieldmom(np.r_[w,-w]);a.append([y.real,y.imag])
    return dict(n=n,gap=float((u[ix[k]]-cut)*np.linalg.norm(recip[0])**2),selected=k-len(filled),tied=len(last),components=a)
if __name__=='__main__':
    a=[shell(m) for m in range(6,21,2)]
    assert abs(complex(*a[1]['components'][0])-free(2))<1.e-12
    Path('joint/data/sizes.json').write_text(json.dumps(a,indent=1)+'\n')
    for v in a:print(v['n'],v['gap'],v['selected'],v['tied'],np.max(np.linalg.norm(v['components'],axis=1)))
