"""Predict angular response from the radial enhancement using fixed powers, and check per-mode contrasts."""
from spin import *
def get(r,seed,nt=3):
    s=[];A=[]
    for j,t in enumerate([[1,0],[1,1],[0,1]][:nt]):
        key='sp'+str(r)+str(t[0])+str(t[1])+'_'+str(seed+1000*j)
        s.append(free(t));A.append(np.load(cache/('waves'+key+'.npy')))
    return np.array(s),np.array(A)
def evaluate(r,seed,ref=None,nt=3):
    s,A=get(r,seed,nt);v=weights()
    raw=(A if ref is None else get(r,ref,nt)[1]).mean((0,1))
    scale=(mask@raw)/(mask@s.mean(0))
    out=dict(scale=scale,predictionSeed=seed if ref is None else ref,scoreSeed=seed)
    x=s-s.mean(0)
    # At every wavevector remove twist-independent terms. Equal-weight least squares through the origin.
    den=mask@np.sum(x*x,0)
    slopes=np.einsum('tcq,tq,bq->cb',A,x,mask)/np.maximum(den,1.e-18)
    out['slope']=summary(slopes)[:5,0];out['denominator']=den
    for i,tag in enumerate(['11','01'][:nt-1],1):
        ds=s[i]-s[0];z=A[i]-A[0];F=(mask*v)@ds
        actual=z@v;ans=dict(free=parts(F.sum()),actual=summary(actual),band=summary(z@(mask[:5]*v).T))
        for power in (1,2,3,4):
            pred=(scale**power)@F
            ans[str(power)]=dict(pred=parts(pred),residual=summary(actual-pred))
        out[tag]=ans
    print(r,seed,scale.round(2),'slope',out['slope'].round(2),flush=True)
    for k in ['11','01'][:nt-1]:
        print(k,'Im',out[k]['actual'][1].round(5),[round(out[k][str(p)]['pred'][1],5) for p in [1,2,3,4]],flush=True)
    save('power'+str(seed),out)
if __name__=='__main__':
    evaluate(32,145100000)
    if 'test' in sys.argv:evaluate(32,146100000,145100000)
