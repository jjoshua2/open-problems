"""python start.py FIT.pkl BETA STEP OUT.pkl : whole numbers of the start for L"""
import program as K, sys, numpy as np, pickle
from coder import encode
REG,x,c0,T=pickle.load(open(sys.argv[1],'rb')); beta=float(sys.argv[2]); step=float(sys.argv[3]); assert REG==K.STARTS; MIR=[K.parity(1,K.mirror),K.parity(-1,K.mirror)]; I=[]; Q=[]
for j,(R,y) in enumerate(zip(REG,x)):
    cl=K.classes(R,MIR,beta,20+j); y={S:(a.astype(float)+a.T)/2 for S,a in y.items()}; y={S:(a+K.paths(len(R)).both(K.moved(R,K.mirror),S,a))/2 for S,a in y.items()}; ref,o=K.plan(cl,False); v=np.concatenate([(t*(cl[S,k][0].T@y[S]@cl[S,m][0]))[i] for S,k,m,t,i in ref])[o]
    out=[]
    for s in (step,2*step,4*step): i=np.rint(v/s).astype(int); i=i[:len(i)-int((i[::-1]!=0).argmax())]; out.append((s,len(i),round(len(encode(i))*1.25)))
    i=np.rint(v/step).astype(int); i=i[:len(i)-int((i[::-1]!=0).argmax())]; I.append(i); print('start',j,len(v),'(step, numbers, characters)',out,flush=True)
pickle.dump((I,beta,step,None),open(sys.argv[4],'wb'),protocol=5)
