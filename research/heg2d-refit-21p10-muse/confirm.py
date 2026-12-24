import numpy as np, json
from common import *
def stats(label,Xbin,evalbin):
    X,la_s,acc=read_X(Xbin);ev=read_eval(evalbin)
    chains,per=X.shape[0],X.shape[1]
    E=ev[:,0].reshape(chains,per)/21*1e6; LA=ev[:,1].reshape(chains,per)
    def rhat(A):
        h=per//2;S=np.concatenate([A[:,:h],A[:,h:2*h]],0)
        W=S.var(1,ddof=1).mean();B=h*S.mean(1).var(ddof=1)
        return np.sqrt(((h-1)/h*W+B/h)/W)
    def ess(A):
        Ac=A-A.mean(1,keepdims=True);n=per
        ac=np.array([np.mean(Ac[:,:n-l]*Ac[:,l:])/np.mean(Ac**2) for l in range(0,40)])
        tau=1+2*np.sum(ac[1:][ac[1:]>0])
        return chains*per/max(tau,1),tau,ac
    e_ess,tau,ac=ess(E)
    out=dict(label=label,nsamp=int(chains*per),E=float(E.mean()),chainSE=float(E.mean(1).std(ddof=1)/np.sqrt(chains)),
             sd=float(E.std()),acc=float(acc.mean()),logabs=float(LA.mean()),rhat_E=float(rhat(E)),rhat_LA=float(rhat(LA)),
             ess=float(e_ess),tau_samples=float(tau),half1=float(E[:,:per//2].mean()),half2=float(E[:,per//2:].mean()),
             chainmean_min=float(E.mean(1).min()),chainmean_max=float(E.mean(1).max()))
    print(json.dumps(out,indent=1));print('autocorr lags1,2,4,8,16',ac[1],ac[2],ac[4],ac[8],ac[16])
    return out
def paired(label,Xbin,ev_own,ev_other):
    # samples from own; estimate E_other by reweight, gain = E_other - E_own (positive if own lower)
    X,_,_=read_X(Xbin);chains,per=X.shape[0],X.shape[1]
    eo=read_eval(ev_own);et=read_eval(ev_other)
    dla=et[:,1]-eo[:,1];w=np.exp(2*(dla-dla.max()));w/=w.mean()
    Eother=np.sum(w*et[:,0])/np.sum(w);Eown=eo[:,0].mean()
    ch=np.repeat(np.arange(chains),per)
    num=np.bincount(ch,weights=w*et[:,0],minlength=chains);den=np.bincount(ch,weights=w,minlength=chains)
    own_ch=eo[:,0].reshape(chains,per).mean(1)
    jk_gain=np.array([((num.sum()-num[c])/(den.sum()-den[c])-(eo[:,0].sum()-own_ch[c]*per)/(chains*per-per))/21*1e6 for c in range(chains)])
    se=np.sqrt((chains-1)/chains*np.sum((jk_gain-jk_gain.mean())**2))
    essfrac=(w.sum()**2)/(len(w)*np.sum(w**2))
    out=dict(label=label,E_own=float(Eown/21*1e6),E_other_rw=float(Eother/21*1e6),
             gain=float((Eother-Eown)/21*1e6),gain_jackknife_SE=float(se),ESSfrac=float(essfrac),dla_sd=float(dla.std()))
    print(json.dumps(out,indent=1));return out
if __name__=='__main__':
    res={}
    res['final']=stats('final direct','confirmFinalX.bin','confirmFinalEval.bin')
    res['base']=stats('base direct','confirmBaseX.bin','confirmBaseEval.bin')
    res['paired_from_final']=paired('gain base-final, final samples','confirmFinalX.bin','confirmFinalEval.bin','confirmFinalEvalBase.bin')
    res['paired_from_base']=paired('gain final-base sign flipped check','confirmBaseX.bin','confirmBaseEval.bin','confirmBaseEvalFinal.bin')
    # paired_from_orig gain = E_final_rw - E_orig = -(gain of final)
    res['direct_gain']=res['base']['E']-res['final']['E']
    res['direct_gain_SE']=float(np.hypot(res['base']['chainSE'],res['final']['chainSE']))
    print('direct gain',res['direct_gain'],'+-',res['direct_gain_SE'])
    json.dump(res,open('confirm.json','w'),indent=1)
