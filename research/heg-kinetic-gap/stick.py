"""Why the old bank misses the nodes. python stick.py N GUIDEBANK OLDBANK"""
from stats import *
def main(n,guide,old):
    c=Cell(n);med=REF[n];ans={};rng=np.random.default_rng(7)
    z=np.load(bank/(guide+'.npz'));x=z['x'].reshape(-1,c.h);q=z['v'][...,3].ravel();w=1/(float(z['c'])+c.K*q)
    step=.21*(30/10)**.25*(14/n)**.15;wd=widths(n)
    # 1. Persistence: start inside or outside the near-node region, drawn from |psi|^2.
    for label,sel in [('near',q>4*med),('bulk',q<1.5*med)]:
        i=np.flatnonzero(sel);i=rng.choice(i,256,p=w[i]/w[i].sum());row={}
        for kind,arg in [('old',dict(mode=2,moves=4,s1=step)),('new',dict(mode=0,moves=n//4,**wd))]:
            out,_=c.walk(arg.pop('mode'),91+n,x[i],24,**arg)
            Q=c.local(out)[...,3]
            row[kind]=dict(moves=arg['moves'],never_moved=[float((out[:,:t+1]==x[i][:,None]).all((1,2)).mean()) for t in (0,3,7,15,23)],
                near=[float((Q[:,t]>4*med).mean()) for t in (0,3,7,15,23)])
        ans[label]=row;print(n,label,row,flush=True)
    # 2. Repair: apply the new kernel to the old bank. It leaves |psi|^2 unchanged.
    z=np.load(bank/(old+'.npz'));x=z['x'][:,::6];v=z['v'][:,::6];one=np.ones(x.shape[:2]);h=x.shape[:2]
    a=near(c,x,v,med);g=-c.K*(v[...,4]+2*v[...,3]);ans['before']=dict(near=se(a),gap=se(g),energy=se(v[...,1]))
    y=x.reshape(-1,c.h)
    for sweeps in (1,3):
        y=c.walk(0,97+sweeps,y,1,burn=(1 if sweeps==1 else 2)-1,**wd)[0][:,-1]
        V=c.local(y.reshape(x.shape));b=near(c,y.reshape(x.shape),V,med);G=-c.K*(V[...,4]+2*V[...,3])
        ans[f'after{sweeps}']=dict(near=se(b),gap=se(G),energy=se(V[...,1]),near_change=se(b-a),energy_change=se(V[...,1]-v[...,1]))
    print(n,{k:v for k,v in ans.items() if k[:2] in('be','af')},flush=True);save(f'stick{n}',ans)
if __name__=='__main__':main(int(sys.argv[1]),*sys.argv[2:])
