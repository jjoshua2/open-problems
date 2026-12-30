"""store.py state.pkl lambda out: twelve-spin gate in few bytes"""
import sys,lzma,base64,pickle; import numpy as np
exec(open('run12/basis.txt').read())
def encode(R,p,lam):
    """R {J: orthogonal matrix between multiplets, path basis}, p {J: input density, trace weight 2J+1 included}"""
    Bi,Bo=bases(); steps=[];data=[];tot=0;big=0
    for J in sorted(R):
        M=Bo[J].T@R[J]@Bi[J]; w=np.diag(Bi[J].T@p[J]@Bi[J]); m=len(w); e=np.round(2*np.log2(np.sqrt(12*lam/np.maximum(w,1e-14)))).astype(int); q=2.**(e/2); off=q>1.6/np.sqrt(m); off=off if m>1 else np.zeros(1,bool); e=np.maximum(np.clip(e,-30,30),np.ceil(2*np.log2(abs(M).max(0)/32000)).astype(int))
        if m==1: e[:]=-2
        K=np.rint(M/2.**(e/2)).astype(int); K[:,off]=0; e[off]=99; steps.append(e.astype(np.int8)); k=K[:,~off]; tot+=k.size; big=max(big,abs(k).max(initial=0)); data.append(k.T.ravel()); print(J,m,'kept',(~off).sum(),'weight dropped %.1e'%w[off].sum(),'max',abs(k).max(initial=0))
    x=np.concatenate(data); s=np.concatenate(steps); y=x.astype('<i2').view(np.uint8); raw=s.tobytes()+y[0::2].tobytes()+y[1::2].tobytes(); z,lc=min(((lzma.compress(raw,format=lzma.FORMAT_RAW,filters=[dict(id=lzma.FILTER_LZMA2,preset=9,lc=lc,lp=0,pb=0)]),lc) for lc in (0,1,2,3)),key=lambda q:len(q[0]))
    n=np.unique(x,return_counts=True)[1]; n=n[n>0]/len(x); print('numbers',tot,'entropy bytes %.0f'%(-(n*np.log2(n)).sum()*len(x)/8),'lzma',len(z)); return base64.b85encode(z).decode(),lc
