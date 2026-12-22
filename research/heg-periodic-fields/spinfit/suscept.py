"""Use within-twist covariances to predict the high-frequency shift from the low-band data."""
from law import *
def run():
    lo=q<3.;nb=sum(lo)
    target=weights()[:,None]*np.stack([q>=3,(q>=3)&(q<3.6),(q>=3.6)&(q<4.2),q>=4.2],1)
    # Entire first stream sets response. Center separately in each twist.
    X=[]
    for key in ['sp3210_145100000','sp3211_145101000','sp3201_145102000']:
        Z=structure(bank(key));A=Z[:,:,lo];Y=Z@target
        X.append(np.concatenate([A,Y.real,Y.imag],axis=2))
    X=np.array(X)
    ss,S=get(32,146100000);ds=ss[1]-ss[2]
    s,F=get(32,145100000);b=(mask@F.mean((0,1)))/(mask@s.mean(0));pred=ds*(b**3@mask)
    out={}
    for ridge in (0.,.05,.25,1.):
        def solve(idx):
            t=X[:,idx];t=t-t.mean((1,2),keepdims=True);t=t.reshape(-1,t.shape[-1])
            f=t[:,:nb];G=f.T@f;B=f.T@t[:,nb:]
            H=np.linalg.solve(G+ridge*np.diag(G.diagonal()),B)
            return H[:,:4]+1j*H[:,4:]
        idx=np.arange(X.shape[1]);H=solve(idx)
        obs=S[1]-S[2]
        HH=np.stack([solve(np.delete(idx,i)) for i in idx])
        train=obs[:,lo].mean(0)@HH
        def cubic(F0):
            radial=(mask@F0.mean((0,1)))/(mask@s.mean(0))
            return (ds*(radial**3@mask))[lo]
        pj=np.stack([cubic(np.delete(F,i,axis=1))@HH[i] for i in idx])
        sj=parts(pj).std(0)*np.sqrt(len(idx)-1)
        transfer={}
        for r,key in [(10,157100000),(20,157200000),(32,146100000)]:
            fs,Xt=get(r,key,nt=2);gap=fs[1]-fs[0];actual=(Xt[1]-Xt[0])@target
            def templ(Z):
                scale=(mask@Z.mean((0,1)))/(mask@fs.mean(0))
                return (gap*(scale**3@mask))[lo]
            tpl=templ(Xt)
            testJack=np.stack([np.delete(actual,i,axis=0).mean(0)-templ(np.delete(Xt,i,axis=1))@H for i in range(Xt.shape[1])])
            se=np.hypot(parts(testJack).std(0)*np.sqrt(len(testJack)-1),parts(tpl@HH).std(0)*np.sqrt(len(HH)-1))
            transfer[str(r)]=dict(estimate=parts(tpl@H),actual=summary(actual),errorDiff=se)
            if ridge==0:print('transfer',r,(tpl@H)[0].imag,summary(actual)[0,1],se[0,1],flush=True)
        v=obs[:,lo]@H;z=obs@target
        r=summary(z-v);t=parts(train).std(0)*np.sqrt(len(idx)-1)
        out[str(ridge)]=dict(components=['tail','wing','peak','high'],nLow=nb,transfer=transfer,cubicSE=sj,
            test=summary(z),forecast=summary(v),trainErr=t,cubic=parts(pred[lo]@H),diff=summary(z-v),
            pooledError=np.hypot(t,r[:,:,1]))
        print(ridge,np.round(np.r_[summary(z)[0,1],summary(v)[0,1],t[0,1],r[0,1],(pred[lo]@H)[0].imag]*1000,4),flush=True)
    Path('spinfit/data/suscept.json').write_text(json.dumps(out,indent=1,default=lambda x:x.tolist())+'\n')
if __name__=='__main__':run()
