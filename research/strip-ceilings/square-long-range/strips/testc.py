"""against lr.energy: rung gates only"""
from cone import *; torch.set_num_threads(2)
S=pickle.load(open('H4a_s.pkl','rb')); D=Dense(S); J=Joined(D); x,R,r=pickle.load(open('H4a_x.pkl','rb')); n=len(Coupling(R,r).keys); cp=Coupling(R,r,x[:n]); phi=x[2*n]
parts=J.energy({'t':cp,'b':Coupling(R,r,x[n:2*n])},{'t':x[2*n],'b':x[2*n+1]},detail=True)[1]; t=time.time()
K=Cone(D,'t',cp); Rl=K.dens(2,True); Ru=K.dens(2,False); rho=to_z(cone_density(Rl,Ru,cp,2),2); print('time',time.time()-t,'trace',torch.trace(rho),'hermitian',float((rho-rho.conj().T).abs().max()),'imag',float(rho.imag.abs().max()),'min eig',float(torch.linalg.eigvalsh(rho).min()))
# rung gates: outer exp(-i phi' Y_i X_j) on every rung (original frame); find the sign by trying both
hb=lambda i,j: bond(4,i,j,-1.,1.,-1.)
for sg in (1,-1):
    k=float(phi)*sg; g=torch.matrix_exp(-1j*k*(pstr('YIXI')+pstr('IYIX'))); 
    o=lambda h: float(torch.trace(rho@g.conj().T@h@g).real)
    print(sg,'seam',.5*o(hb(0,2)),.5*o(hb(1,3)),'hor',o(hb(0,1)),o(hb(2,3)),'reference',float(parts['seamt']),float(parts['hor0t']))
