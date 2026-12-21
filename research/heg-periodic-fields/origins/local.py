"""Exchange-adjusted residual before and after a density extrapolation."""
from stationary import *
def score(tag,t,F):
    g=np.load(cache/('ring'+tag+'.npy')).reshape(*F.shape,2,9)
    def v(t):
        W=np.exp(2*t*(F-F.mean()));a=leave((W[:,:,None,None]*g).mean(1))
        return ((a[:,:,1]-a[:,:,2])/a[:,:,0])@[-1.,1.],W.mean()**2/np.mean(W*W)
    a,_=v(0.);b,ess=v(t)
    print(tag,np.round(np.array([jk(a),jk(b),jk(b-a)])*100,3).tolist(),round(ess,3),flush=True)
    return dict(old=jk(a),new=jk(b),delta=jk(b-a),ess=ess,t=t)
if __name__=='__main__':
    a=json.loads((dest/'implicit.json').read_text())['bare26_30'];data={}
    for tag in sys.argv[1:]:
        E,F,*_,n,r=load_bank(tag)
        t=a['t'][0]+a['slope'][0]*2*np.sqrt(30)*(np.sqrt(r)-np.sqrt(30))
        data[tag]=score(tag,t,F)
    (dest/'local.json').write_text(json.dumps(data,indent=1))
