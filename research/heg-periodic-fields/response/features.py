"""First half fits, second half scores the energy difference on identical draws."""
from measure import *
out=Path('response/data')
def dump(key,z):(out/(key+'.json')).write_text(json.dumps(z,indent=1,allow_nan=False))
def result(key):return json.loads((out/(key+'.json')).read_text())
def bank(key):return np.load(cache/(key+'.npy'),mmap_mode='r')
def geom(y):return {59:(2,26,False),155:(2,74,False),235:(2,114,False),135:(2,64,True),169:(3,54,False)}[y.shape[-1]]
def feature(y,r,cols,source=calc):
    d,n,tri=geom(y)
    x=y[:,:,7:].reshape(-1,n*d);k=5e5/n/r**2;P=[];Q=[]
    for i in range(0,len(x),96):
        a=source(x[i:i+96],d,n,tri)[:,cols]
        g=a[:,:,1:]
        P.append(a[:,:,0].copy());Q.append(k*(g@g.transpose(0,2,1)))
    h=y.shape[:2]
    return y[:,:,5].copy(),np.concatenate(P).reshape(*h,-1),np.concatenate(Q).reshape(*h,len(cols),len(cols))
def moments(data):
    e,f,q=data;c=f.mean((0,1));x=f-c
    return np.mean(x*(e-e.mean())[:,:,None],(0,1)),q.mean((0,1)),c
def split(a,i):return tuple(v[:len(v)//2] if i==0 else v[len(v)//2:] for v in a)
def gate(x,s=2.):
    z=x/s;u=z/np.hypot(1,z)
    return s*(np.arcsinh(z)+u**3/6+.175*u**5),(1+.5*u*u*(1-u*u)+.875*u**4*(1-u*u))/np.hypot(1,z)
def score(a,t,c,s=2.):
    e,f,q=a;v,g=gate((f-c)@t,s)
    W=np.exp(2*v);h=e+g*g*np.sum((q@t)*t,axis=-1)
    change=leave(e)-leave(W*h)/leave(W)
    return change,dict(gain=err(change),ess=W.mean()**2/(W*W).mean(),peak=W.max()/W.mean())
def choose(b,G,U,ridge=.006):
    return -U@fit(U.T@G@U,U.T@b,ridge)
def trial(tag,r):
    y=bank(tag);d,n,t=geom(y)
    a=feature(y[:,::max(1,y.shape[1]//650)],r,np.r_[:10,20:40])
    b,G,c=moments(split(a,0));test=split(a,1);p=np.eye(len(c))
    q=.42-2/(d+1);h=q*q*p[10]+2*q*p[11]+p[12];spin=q*q*p[15]+2*q*p[18]+p[19]
    R=p[:10];D=p[:20];Q=p[[20,25]]
    models=dict(pair=R,charge=np.vstack([R,h]),combo=np.vstack([R,h,spin,Q]),dip=D,chargeQuad=p[:21],both=np.vstack([D,Q]),full=p)
    ans={};gains={}
    for key,A in models.items():
        t=choose(b,G,A.T);v,rec=score(test,t,c);gains[key]=v
        ans[key]=dict(params=t.tolist(),offset=-t@c,forecast=-b@t,**rec)
    for key,ref in [('chargeQuad','dip'),('both','dip'),('full','dip'),('combo','charge')]:
        ans[key]['extra']=err(gains[key]-gains[ref])
    dump('screen'+tag,ans)
    print(tag,[(k,round(v['gain'][0],3),round(v['gain'][1],3),round(v['ess'],2),np.round(v.get('extra',[]),2).tolist()) for k,v in ans.items()],flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        key,r=arg.split(':');trial(key,int(r))
