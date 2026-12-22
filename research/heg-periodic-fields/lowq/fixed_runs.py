"""Native direct sampling using a frozen profile and ordinary or guided target."""
from kernels import *
def par(a,row):
    t=np.array(row['t']);k=a.idx[row['shape']]
    u=np.c_[a.F[:,:3],t[a.col+a.F[:,3]],np.zeros(len(a.F))]
    u=u[u[:,3]!=0.]
    return np.r_[a.p[:-36],t[:30],row['offset'],t[30],t[k],2.5,0,int(row['shape'][1:])/100,0,0.,2.5,0.,.3,len(u),u.ravel()]
def run(id,key,seed,spec):
    a=setup_case(id);m=model(a);row=read('fit'+id)[key];p=par(a,row)
    y=m.draw(p,seed,*spec);stats=desc(y);check=fdcheck(m,p,y[0,0,7:])
    tag='dir'+key+id
    np.save(cache/tag,y);write(tag,dict(stats=stats,seed=seed,spec=spec,fd=check,params=p))
    print(tag,stats,flush=True)
if __name__=='__main__':
    for j,k in enumerate(['P05','P15']):run('B90',k,186005400+1000*j,[16,736,4000,6])
