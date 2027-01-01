"""stored numbers for the entry: python final.py X STATE.pkl beta step OUT.pkl   |   python final.py L FIT.pkl beta step OUT.pkl"""
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); import kfl2 as K, numpy as np, pickle, math, lzma, base64
def packed(X,cl,odd):
    ref,o=K.plan(cl,odd); return np.concatenate([(t*(cl[S,k][0].T@X[S]@cl[S,m][0]))[i] for S,k,m,t,i in ref])[o]
def enc(v):
    z=np.where(v>=0,2*v,-2*v-1).astype(np.uint16); assert (z<65536).all(); raw=(z&255).astype(np.uint8).tobytes()+(z>>8).astype(np.uint8).tobytes(); c=lzma.compress(raw,format=lzma.FORMAT_RAW,filters=[dict(id=lzma.FILTER_LZMA2,lc=0,lp=0,pb=0,preset=9|lzma.PRESET_EXTREME)]); s=base64.b85encode(c).decode(); assert np.array_equal(K.numbers(s),v); return s
def state(name):
    d=pickle.load(open(name,'rb')); T=round(math.exp(d['lt'][0])*2**20)/2**20; X=[]
    for R,h in K.OVERLAPS:
        k=next(k for k,(i,j,r,m) in enumerate(d['overlaps']) if set(map(tuple,r))==set(R)); r=[tuple(p) for p in d['overlaps'][k][2]]; m=d['overlaps'][k][3]; assert all(tuple(m[p])==h(p) for p in m); w=K.word([r.index(p) for p in R]); rp=K.paths(len(R)); X.append({S:rp.both(w,S,(x.astype(float)+x.T)/2) for S,x in d['X'][k].items()})
    return X,T,d
STARTS=[[K.SITES[i] for i in r] for r in ((0,1,2,3,4,5,6,7,12,13,14,15),(0,1,2,3,4,5,8,9,10,11,12,13))]; MIR=[K.parity(1,K.mirror),K.parity(-1,K.mirror)]
if __name__=='__main__':
    kind,src,beta,step,out=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]),sys.argv[5]; I=[]; Q=[]
    if kind=='X':
        X,T,d=state(src)
        for j,((R,h),irr) in enumerate(zip(K.OVERLAPS,K.CLASSES)):
            cl=K.classes(R,irr,beta,5+j); Y={S:x/T for S,x in X[j].items()}; Y={S:(x-K.paths(len(R)).both(K.moved(R,h),S,x))/2 for S,x in Y.items()}
            if j==1: Y={S:(x+K.paths(len(R)).both(K.moved(R,K.mirror),S,x))/2 for S,x in Y.items()}
            v=packed(Y,cl,True); i=np.rint(v/step).astype(int); i=i[:len(i)-int((i[::-1]!=0).argmax())]; I.append(i); q=K.unpack(R,cl,True,step*i); full=K.unpack(R,cl,True,v); print('region',j,len(v),'->',len(i),'characters',len(enc(i)),'back %.1e'%max(float(abs(full[S]-Y[S]).max()) for S in Y),flush=True); Q.append({S:T*x for S,x in q.items()})
        A0,err=K.exponent(Q,T); pickle.dump((I,T,beta,step,A0,err),open(out,'wb'),protocol=5)
    else:
        REG,x,c0,T=pickle.load(open(src,'rb')); assert REG==STARTS
        for j,(R,y) in enumerate(zip(REG,x)):
            cl=K.classes(R,MIR,beta,20+j); y={S:(a.astype(float)+a.T)/2 for S,a in y.items()}; y={S:(a+K.paths(len(R)).both(K.moved(R,K.mirror),S,a))/2 for S,a in y.items()}; v=packed(y,cl,False); i=np.rint(v/step).astype(int); i=i[:len(i)-int((i[::-1]!=0).argmax())]; full=K.unpack(R,cl,False,v); print('start',j,len(v),'->',len(i),'characters',len(enc(i)),'back %.1e'%max(float(abs(full[S]-y[S]).max()) for S in y),flush=True); I.append(i); Q.append(K.unpack(R,cl,False,step*i))
        pickle.dump((I,beta,step,Q),open(out,'wb'),protocol=5)
