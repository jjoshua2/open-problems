# SPDX-License-Identifier: Apache-2.0
"""Exact conditional second moments over unselected times, compression and split clusters."""
from wave_block import *
def probe(name):
    k=wf.keys[name]
    n,r,u,L=box(k)
    raw=np.load(Path(wf.folder,k+'.npz'))['rows'][:,[0,26,53,79]].reshape(96,-1)
    x,g=positions(raw,n)
    seeds=x[::4][:4]
    scales=np.array([.85,.70,.55,.40,.30,.25,.22,.19,.16,.14,.12,.10,.08,.06,.04])
    compressed=(.5+scales[:,None,None,None]*(seeds-.5)).reshape(-1,n,2)
    two=compressed.copy()
    two[:,:n//2,0]+=.25
    two[:,n//2:,0]-=.25
    x=np.concatenate([x,compressed,two])
    z=np.zeros(2*n)
    out=[]
    for i,point in enumerate(x):
        v=g[i] if i<96 else z
        V=np.zeros(5)
        rad=0.
        for j in range(8):
            d,h,T=fields(point[None],v[None],n/26)[2:]
            A=np.eye(2*n)+h[0]/8
            l=np.linalg.eigvalsh(A)
            _,_,c,dv,radius=dense(A,T[0]/8,z,z)
            naive=cv2(np.log(l))
            V+=np.array([np.inf if naive is None else naive,cv2(np.log(l)+1-l),c,dv,np.log(l).sum()])
            rad=max(radius,rad)
            point=point+d.reshape(n,2)/8
            v=A@v
        out.append([*V[:3],np.sqrt(V[3])*1e6/(2*n*L**2),V[4],rad])
    out=np.array(out)
    result={}
    for tag,val in zip(['regular','compressed','split'],np.split(out,[96,156])):
        m={}
        for j,label in enumerate(['plain','trace','block']):
            l=val[:,j]
            a=np.sqrt(np.expm1(np.minimum(l,700.)))
            m[label]=dict(median_cv=np.median(a),worst_cv=a.max() if l.max()<700 else 'overflow_or_infinite',
                          capped_count=int((l>=700).sum()))
        if tag=='regular':m['slope_se']=[np.median(val[:,3]),val[:,3].max()]
        m.update(logdet=[val[:,4].min(),val[:,4].max()],radius_max=val[:,5].max(),count=len(val))
        result[tag]=m
        print(name,tag,m,flush=True)
    return result
if __name__=='__main__':save('volume_stress.json',{name:probe(name) for name in wf.keys})
