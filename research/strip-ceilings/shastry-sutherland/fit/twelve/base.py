import sys; sys.argv=['x','../ss/h8c_state.pkl','../ss/h8c_p.pt','8','200','b0','.6792','0','60','3e-3','2']; import pickle
from qgloop import *
import qgloop
S.truncate(200); show=lambda e: f'{(e+plain())/R.n:.7f}'
EV=R.values(S.AL); D,a=symmetric(R.dens(EV)); say(S.size(),a); Ed,e=new_edges(D,p,None,2); say('QG gates as they were',show(e))
p,q=optimise(Ed,p,40,.6792,S_=proj,say=lambda *a:0,sym=True); Ed,e=new_edges(D,p,Ed); say(q,'fitted',show(e))
q0=torch.zeros_like(p); q0[1]=p[1]; Ed,e=new_edges(D,q0,None,2); say('G only, unfitted',show(e))
