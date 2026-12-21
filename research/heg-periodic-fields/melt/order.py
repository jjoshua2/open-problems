from bonds import *
def evaluate(file):
    y=np.load(cache/file);h=y.shape[:2]
    x=y[:,:,7:].reshape(-1,74,2)
    i,j=np.triu_indices(74,1);L=np.sqrt(74*np.pi)
    ans=[]
    for pos in range(0,len(x),128):
        q=x[pos:pos+128]
        d=q[:,i]-q[:,j];d-=L*np.rint(d/L)
        a=(d*d).sum(2)
        u=a*np.sqrt(3)/(2*np.pi)
        t=np.clip(3.3-np.sqrt(a),0,1)
        z=(d[:,:,0]+1j*d[:,:,1])**2*np.sqrt(3)/(2*np.pi)
        w=np.exp(3-3*u)*t**3*(10-15*t+6*t*t)*z**3
        ans.append(abs(w.sum(1)/222)**2)
    v=np.concatenate(ans)
    assert abs(v[0]-features(x[:1])[2]['sixGlobal'][0])<1e-12
    return descr(v.reshape(h))
a={k:evaluate(k) for k in ['hold74_30.npy','direct74.npy']}
print(a)
(rootm/'order.json').write_text(json.dumps(a,indent=1))
