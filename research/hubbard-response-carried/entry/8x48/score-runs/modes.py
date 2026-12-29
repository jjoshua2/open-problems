import pickle,numpy as np
d=pickle.load(open('/home/claude/rs/r/offck_176b.pkl','rb'))['v']; b=lambda k: np.concatenate([np.real(np.asarray(x)).reshape(128,-1) for x in d[k]],1)
e,l=b('e_b')/384,b('l_b'); T=e.shape[1]; md=np.median(l,1); M=np.median(md); hi=md>M+1
print('chains',hi.sum(),'median shift',np.round(np.sort(md-M)[-14:],2),'lowest',np.round(np.sort(md-M)[:5],2),'within-chain sd',l.std(1).mean())
print('E high %.5f(%.5f) others %.5f(%.5f)'%(e[hi].mean(),e[hi].mean(1).std(ddof=1)/hi.sum()**.5,e[~hi].mean(),e[~hi].mean(1).std(ddof=1)/(~hi).sum()**.5))
q=np.array_split(np.arange(T),4); print('high chains medians per quarter minus overall'); print(np.round(np.array([[np.median(l[c][i])-M for i in q] for c in np.flatnonzero(hi)]),1))
allq=np.array([[np.median(l[c][i])-M for i in q] for c in range(128)]); print('sd of quarter medians',allq.std(0),'corr of successive quarters',[np.corrcoef(allq[:,i],allq[:,i+1])[0,1].round(2) for i in range(3)])
