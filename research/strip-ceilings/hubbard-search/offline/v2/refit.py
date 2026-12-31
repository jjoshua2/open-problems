"""refit gates on a stored state, no sweeps: refit.py in.pkl out.pkl steps"""
from loop import *
fin,fout,fs=sys.argv[1],sys.argv[2],int(sys.argv[3]); d=pickle.load(open(fin,'rb')); st,th=d['strings'],d['th']; t0=time.time()
class X: pass
s=X(); s.A=d['A']; s.C=d['C']; s.N=28; s.W=8
z=evaluate(s,th,fs); print('E %.6f -> %.6f'%(z['E0'],z['E']),'err %.0e %.0e'%z['err'],'%.0fs'%(time.time()-t0),flush=True); st=couplings(z['S'],z['G']); pickle.dump(dict(A=s.A,C=s.C,strings=st,th=z['th'],E=z['E']),open(fout,'wb')); print('done %.0fs'%(time.time()-t0))
