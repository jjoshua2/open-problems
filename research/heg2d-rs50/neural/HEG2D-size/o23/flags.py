import sys; sys.path.insert(0,'/workspace/o23_shell_response')
import fresh_eval as fe
from audit import diag
import projected as pj
import numpy as np
for n in ['f20h','f40c','f20']:
    folder,k=fe.fresh[n].split('/')
    z=np.load(fe.Path(folder,k+'_arms.npz'))['z'][1:5]
    a=np.load(fe.out/(n+'_jets.npz'))['z']
    B,_=fe.sn.choose(k); q=np.load(fe.out/(n+'_finite.npz'))['quadratic']
    for i,tag in enumerate(['along','null']):
        t=a@B[i]
        arms=[]
        for sign in [1,-1]:
            y=z.copy(); y[:,:,:,0]+=sign*t[:,:,0]
            for j in range(4): y[j,:,:,1]+=sign*t[:,:,1+j]+q[:,:,j%2,i]
            arms.append(y)
        x=np.vstack(arms)
        v=[pj.describe(w) for w in x]
        d={j:diag(x,{a_:int(b) for a_,b in enumerate(row) if b}) for j,row in zip(fe.dp.labels,np.hstack([fe.dp.mat,-fe.dp.mat]))}
        print(n,tag,'arms:',[(round(r['ess'],3),round(r['peak'],3),round(r['rhat'],3),[round(s,2) for s in r['split_z']],r['ok']) for r in v])
        print('    contrasts:',{j:(round(dd['rhat'],3),[round(s,2) for s in dd['split_z']]) for j,dd in d.items()})
