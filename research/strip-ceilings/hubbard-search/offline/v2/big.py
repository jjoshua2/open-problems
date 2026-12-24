"""larger sizes from a stored state: big.py in.pkl plan(DxPxK,...) : re-evaluates couplings after every cycle"""
from senergy import *
import resource
f=sys.argv[1]; plan=[tuple(int(y) for y in x.split('x')) for x in sys.argv[2].split(',')]; cut=float(sys.argv[3]); out=sys.argv[4] if len(sys.argv)>4 else None
d=pickle.load(open(f,'rb')); t0=time.time(); G=None
import torch
sys.path.insert(0,'/home/user/hub'); from plaq import gate4
G=[gate4(torch.tensor(x)).numpy() for x in d['th']]; Q,w,l=build(8,d['strings'],cut=cut); s=Half(Q,8,28); s.start(d['A'],d['C']); s.middle(12); print('start %.1fs'%(time.time()-t0),flush=True)
for D,p,K in plan:
    x=s.cycle(D,p,K); t1=time.time(); P=Proof(s.A,s.C,28,8); er,xr=P.rows(); es,xs,g=seam_energy(G,P); t2=time.time(); print('D',D,p,'size',s.size(16),'E %.6f'%((er+es)/32),'error %.1e %.1e'%(xr/32,xs/32),'cut %.1e'%s.maxerr,'evaluation %.1fs total %.1fs'%(t2-t1,t2-t0),'memory %.2f GB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6),flush=True)
    Q,w,l=build(8,strings_from(g),cut=cut); s.Q=Q; del P; s.start(s.A,s.C)
if out: pickle.dump(dict(A=s.A,C=s.C,strings=strings_from(g),th=d['th'],E=(er+es)/32),open(out,'wb'))
