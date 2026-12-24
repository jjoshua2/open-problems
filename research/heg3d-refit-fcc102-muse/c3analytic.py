"""Analytic grad/lap of bounded crowding term (Muse), FD-checked."""
import numpy as np
ELLS=np.array([1.0,2.0,4.0]); LC=6.514446; SCALE=10.0; N=102; NUP=51

def grad_lap(alpha,d,dist):
    """d (B,N,N,3) MIC r_i-r_j, dist (B,N,N). Returns grad (B,N,3), lap (B,), phi (B,N,6), w (B,N)"""
    B=len(dist); spin=np.array([0]*NUP+[1]*(N-NUP))
    same=(spin[:,None]==spin[None,:]); off=~np.eye(N,dtype=bool)
    dhat=np.zeros_like(d); nz=dist>0
    dhat[nz]=d[nz]/dist[nz][:,None]
    # per k data
    phis=[]; As=[]; a_list=[]; gp_list=[]; gpp_list=[]; mask_list=[]
    for ell in ELLS:
        inside=(dist<LC)&off[None]
        t=dist/LC
        g=np.where(inside,np.exp(-(dist/ell)**2)*(1-t*t)**3,0.0)
        # g' , g''
        e=np.exp(-(dist/ell)**2); u=(1-t*t)
        gp=np.where(inside,e*(-2*dist/ell**2)*u**3+e*3*u**2*(-2*dist/LC**2),0.0)
        # derivative of gp: use symbolic via f=e*u^3, f'/f = -2r/ell^2 -6r/(LC^2 u)
        # f''=f*(h^2+h'), h=-2r/ell^2-6r/(LC^2 u), h'=-2/ell^2-6/(LC^2 u)-12 r^2/(LC^4 u^2)
        with np.errstate(divide='ignore',invalid='ignore'):
            h=-2*dist/ell**2-6*dist/(LC**2*np.where(u==0,1,u))
            hp=-2/ell**2-6/(LC**2*np.where(u==0,1,u))-12*dist**2/(LC**4*np.where(u==0,1,u)**2)
            gpp=np.where(inside,g*(h*h+hp),0.0)
        gp=np.where(off[None],gp,0.0); gpp=np.where(off[None],gpp,0.0)
        for mask in (same,~same):
            gm=np.where(mask[None],g,0.0)
            c=gm.sum(2); phi=(c*c-np.sum(gm*gm,2))/SCALE
            a=2*(c[:,:,None]-gm)/SCALE
            a=np.where(mask[None]&off[None],a,0.0)
            A=np.sum((a*gp)[...,None]*dhat,axis=2)  # (B,N,3) dPhi_i/dr_i
            phis.append(phi); As.append(A); a_list.append(a)
            gp_list.append(gp); gpp_list.append(gpp); mask_list.append(mask)
    phi=np.stack(phis,axis=2); w=phi@alpha
    hp_=1.0/np.cosh(w/0.5)**2                 # h'
    hpp=-4*hp_*np.tanh(w/0.5)                 # h''
    grad=np.zeros((B,N,3)); lap=np.zeros(B)
    grad_w_self=sum(alpha[k]*As[k] for k in range(6))  # grad_m w_m
    for k in range(6):
        if alpha[k]==0: continue
        a=a_list[k]; gp=gp_list[k]; gpp=gpp_list[k]; A=As[k]
        # B_m = sum_i h'_i a_im gp_im dhat_im
        coeff=hp_[:,:,None]*a*gp  # [b,i,m]
        Bvec=np.sum(coeff[...,None]*dhat,axis=1)  # sum over i -> (B,N(m),3)
        grad+=alpha[k]*(hp_[...,None]*A-Bvec)
        # div A_m
        # Atilde_m = sum_{l in s} gp_ml dhat_ml
        mask=mask_list[k]
        Atilde=np.sum((np.where(mask[None],gp,0.0))[...,None]*dhat,axis=2)
        grad_a_dot=np.sum((2/SCALE)*(np.sum(Atilde[:,:,None,:]*dhat,axis=3)-gp)*gp,axis=2) \
            if False else None
        # sum_j (grad_m a_mj).(gp_mj dhat_mj); grad_m a_mj=2/S*(Atilde_m-gp_mj dhat_mj)
        term1=(2/SCALE)*(np.sum(Atilde*np.sum(gp[...,None]*dhat,axis=2),axis=2)-np.sum(gp*gp,axis=2))
        # wait Atilde already masked gp; sum_j gp_mj dhat_mj over j in s = Atilde. But term1 sum over j in s only:
        # (2/S)[Atilde . sum_{j in s} gp dhat - sum_{j in s} gp^2]
        term1=(2/SCALE)*(np.sum(Atilde*Atilde,axis=2)-np.sum(np.where(mask[None],gp,0.0)**2,axis=2))
        with np.errstate(divide='ignore',invalid='ignore'):
            lapg=np.where(dist>0,gpp+2*np.where(dist>0,gp/np.where(dist>0,dist,1),0.0),0.0)
        divA=term1+np.sum(a*lapg,axis=2)
        # div B_m
        # grad_m h'_i = h''_i * (-sum_k' alpha_k' a^k'_im gp^k'_im dhat_im), i!=m
        # S_im vector = sum_k' alpha_k' a^k'_im gp^k'_im dhat_im
        Svec=np.zeros((B,N,N,3))
        for kk in range(6):
            if alpha[kk]==0: continue
            Svec+=alpha[kk]*(a_list[kk]*gp_list[kk])[...,None]*dhat
        # sum_i (grad_m h'_i).(a_im gp_im dhat_im) = -sum_i h''_i S_im . (a_im gp_im dhat_im)
        divB1=-np.sum(hpp[:,:,None]*np.sum(Svec*(a*gp)[...,None]*dhat,axis=3),axis=1)  # (B,N m)
        divB2=np.sum(hp_[:,:,None]*a*(-lapg),axis=1)
        divB=divB1+divB2
        lap+=alpha[k]*np.sum(hpp*np.sum(grad_w_self*A,axis=2)+hp_*divA-divB,axis=1)
    return grad,lap,phi,w
