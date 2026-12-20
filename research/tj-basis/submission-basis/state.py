"""tJ T/J variational-basis state (fast pair-minor engine).
psi = R psi_base, R = c0 + c1 t1 + c2 w1 + c3 t2 + c4 tw + c5 w2, where
t1=(T psi_base)/psi_base, w1=(W psi_base)/psi_base, t2=(T^2 psi_base)/psi_base,
tw=((TW+WT) psi_base)/psi_base, w2=(W^2 psi_base)/psi_base, H=T+W
(T=hopping, W=exchange incl. diagonal). Basis span contains the two-Lanczos-step
span {1,H,H^2} as a subspace. Base: Gutzwiller AGP (trans+AF+stripe) x
hole/spin Jastrow x 3-body correlators (226 params, own SR training).
Exact minor algebra; validated vs C engine ingredients and exact 4x4 ED.
"""
import flax.linen as nn

import numpy as np, math
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)


def square_geom(L):
    N=L*L
    coords=np.array([(i//L,i%L) for i in range(N)],dtype=np.int32)
    dx=(coords[:,None,0]-coords[None,:,0])%L; dy=(coords[:,None,1]-coords[None,:,1])%L
    trans_idx=dx*L+dy
    adx=np.minimum(dx,L-dx); ady=np.minimum(dy,L-dy)
    u=np.minimum(adx,ady); v=np.maximum(adx,ady)
    pairs=sorted({(int(u[i,j]),int(v[i,j])) for i in range(N) for j in range(N)})
    pm={p:k for k,p in enumerate(pairs)}
    sym_idx=np.array([[pm[(int(u[i,j]),int(v[i,j]))] for j in range(N)] for i in range(N)],dtype=np.int32)
    stag=np.array([1.0 if ((i//L)+(i%L))%2==0 else -1.0 for i in range(N)])
    stripe=np.array([stag[i]*math.cos(2*math.pi*((i//L)+0.5)/L) for i in range(N)])
    return trans_idx,sym_idx,len(pairs),stag,stripe

def build_bonds(L):
    b=[]
    for x in range(L):
        for y in range(L):
            i=x*L+y; b.append((i,((x+1)%L)*L+y)); b.append((i,x*L+(y+1)%L))
    return np.array(b,dtype=np.int32)



def det4(M):
    # explicit determinant, M (...,4,4)
    a,b,c,d=M[...,0,0],M[...,0,1],M[...,0,2],M[...,0,3]
    e,f,g,h=M[...,1,0],M[...,1,1],M[...,1,2],M[...,1,3]
    i,j,k,l=M[...,2,0],M[...,2,1],M[...,2,2],M[...,2,3]
    m,n,o,p=M[...,3,0],M[...,3,1],M[...,3,2],M[...,3,3]
    return (a*(f*(k*p-l*o)-g*(j*p-l*n)+h*(j*o-k*n))
            -b*(e*(k*p-l*o)-g*(i*p-l*m)+h*(i*o-k*m))
            +c*(e*(j*p-l*n)-f*(i*p-l*m)+h*(i*n-j*m))
            -d*(e*(j*o-k*n)-f*(i*o-k*m)+g*(i*n-j*m)))

class FastBase:
    def __init__(self,L,J,params,n_up):
        self.L=L; self.N=L*L; self.J=float(J); self.n=n_up
        trans,sym,nsym,stag,stripe=square_geom(L)
        F=(params['f_trans'][trans]+stag[:,None]*params['f_af'][trans]
           +stripe[:,None]*params['f_stripe'][trans])
        self.F=jnp.asarray(F); self.Vh=jnp.asarray(params['v_hole'][sym])
        self.Vs=jnp.asarray(params['v_spin'][sym]); self.w3=jnp.asarray(params['w3_body'])
        bonds=build_bonds(L); self.bonds=bonds
        self.bi=jnp.asarray(bonds[:,0]); self.bj=jnp.asarray(bonds[:,1]); self.nb=len(bonds)
        N=self.N; nb=self.nb
        lo=np.minimum(bonds[:,0],bonds[:,1]); hi=np.maximum(bonds[:,0],bonds[:,1])
        between=np.zeros((nb,N))
        for b in range(nb): between[b,lo[b]+1:hi[b]]=1
        self.between=jnp.asarray(between)
        perm=np.tile(np.arange(N),(nb,1))
        for b,(i,j) in enumerate(bonds): perm[b,i]=j; perm[b,j]=i
        self.perm=jnp.asarray(perm)
        def site(a,b): return (a%L)*L+(b%L)
        def neigh(s):
            a,b=s//L,s%L
            return [s,site(a+1,b),site(a-1,b),site(a,b+1),site(a,b-1)]
        def plaq(p):
            a,b=p//L,p%L
            return [p,site(a+1,b),site(a,b+1),site(a+1,b+1)]
        centers=[neigh(c) for c in range(N)]; plaqs=[plaq(p) for p in range(N)]
        def affected(groups,i,j): return [g for g in groups if i in g or j in g]
        cb=[affected(centers,int(i),int(j)) for i,j in bonds]
        pb=[affected(plaqs,int(i),int(j)) for i,j in bonds]
        def pad(groups_list,width):
            A=max(len(g) for g in groups_list)
            idx=np.zeros((nb,A,width),dtype=np.int32)
            src=np.zeros_like(idx); mask=np.zeros((nb,A))
            for b,(g,(i,j)) in enumerate(zip(groups_list,bonds)):
                for a,grp in enumerate(g):
                    idx[b,a]=grp; mask[b,a]=1.0
                    src[b,a]=[j if s==i else i if s==j else s for s in grp]
            return idx,src,mask
        c_idx,c_src,c_mask=pad(cb,5); p_idx,p_src,p_mask=pad(pb,4)
        self.c_idx,self.c_src,self.c_mask=jnp.asarray(c_idx),jnp.asarray(c_src),jnp.asarray(c_mask)
        self.p_idx,self.p_src,self.p_mask=jnp.asarray(p_idx),jnp.asarray(p_src),jnp.asarray(p_mask)
        self.c_mask_np=c_mask; self.p_mask_np=p_mask
        bi,bj=bonds[:,0],bonds[:,1]
        slots=np.stack([np.broadcast_to(bi[:,None],(nb,nb)),np.broadcast_to(bj[:,None],(nb,nb)),
                        np.broadcast_to(bi[None,:],(nb,nb)),np.broadcast_to(bj[None,:],(nb,nb))],axis=-1).copy()
        dedup=np.ones((nb,nb,4))
        for k in range(4):
            for l in range(k):
                dedup[:,:,k]*=(slots[:,:,k]!=slots[:,:,l])
        src=np.zeros_like(slots)
        for b in range(nb):
            for c in range(nb):
                src[b,c]=perm[b,perm[c,slots[b,c]]]
        self.slots=jnp.asarray(slots); self.dedup=jnp.asarray(dedup); self.slot_src=jnp.asarray(src)
        Vh_np=params['v_hole'][sym]; Vs_np=params['v_spin'][sym]
        self.Vh_slots=jnp.asarray(Vh_np[slots[:,:,:,None],slots[:,:,None,:]])
        self.Vs_slots=jnp.asarray(Vs_np[slots[:,:,:,None],slots[:,:,None,:]])
        # close pairs for j3 correction: dJ3_c(y_b)!=dJ3_c(x) only if bond b sites
        # lie in affected centers/plaquettes of bond c (or vice versa via src sites)
        def sites_of(idx,mask):
            s=set()
            for a in range(idx.shape[0]):
                if mask[a]>0: s.update(idx[a].tolist())
            return s
        close=[]
        for b in range(nb):
            bs={int(bi[b]),int(bj[b])}
            for c in range(nb):
                cs=sites_of(c_idx[c],c_mask[c])|sites_of(p_idx[c],p_mask[c])
                if bs & cs: close.append((b,c))
        close=np.array(close,dtype=np.int32)
        self.close_b=jnp.asarray(close[:,0]); self.close_c=jnp.asarray(close[:,1])
        self.nclose=len(close)
        # j3 correction index arrays for close pairs: pi_b applied to c_idx[c] etc.
        self.cc_idx=jnp.asarray(perm[close[:,0][:,None,None],c_idx[close[:,1]]])  # (P,A,5)
        self.cc_src=jnp.asarray(perm[close[:,0][:,None,None],c_src[close[:,1]]])
        self.cp_idx=jnp.asarray(perm[close[:,0][:,None,None],p_idx[close[:,1]]])
        self.cp_src=jnp.asarray(perm[close[:,0][:,None,None],p_src[close[:,1]]])
        self.cc_mask=jnp.asarray(c_mask[close[:,1]]); self.cp_mask=jnp.asarray(p_mask[close[:,1]])

    def j3(self,h,sz):
        L=self.L; shp=h.shape[:-1]
        h2=h.reshape(shp+(L,L)); s2=sz.reshape(shp+(L,L))
        sxp=jnp.roll(s2,-1,axis=-2); sxm=jnp.roll(s2,1,axis=-2)
        syp=jnp.roll(s2,-1,axis=-1); sym_=jnp.roll(s2,1,axis=-1)
        t1=jnp.sum(h2*(sxp*sxm+syp*sym_),axis=(-2,-1))
        t2=jnp.sum(h2*(sxp+sxm)*(syp+sym_),axis=(-2,-1))
        sxyp=jnp.roll(sxp,-1,axis=-1)
        hplaq=h2+jnp.roll(h2,-1,axis=-2)+jnp.roll(h2,-1,axis=-1)+jnp.roll(jnp.roll(h2,-1,axis=-2),-1,axis=-1)
        sb=s2*sxp+s2*syp+sxp*sxyp+syp*sxyp
        t3=jnp.sum(hplaq*sb,axis=(-2,-1))
        t4=jnp.sum(s2*sxp*syp*sxyp,axis=(-2,-1))
        w=self.w3
        return w[0]*t1+w[1]*t2+w[2]*t3+w[3]*t4

    def logJ(self,nu,nd):
        h=1-nu-nd; sz=nu-nd
        return (0.5*jnp.einsum('bi,ij,bj->b',h,self.Vh,h)
                +0.5*jnp.einsum('bi,ij,bj->b',sz,self.Vs,sz)+self.j3(h,sz))

    def logpsi(self,x):
        N=self.N; nd=x[:,:N]; nu=x[:,N:]
        iu=jnp.argsort(-nu,axis=1,stable=True)[:,:self.n]
        idd=jnp.argsort(-nd,axis=1,stable=True)[:,:self.n]
        M=self.F[iu[:,:,None],idd[:,None,:]]
        sign,logabs=jnp.linalg.slogdet(M)
        return logabs+self.logJ(nu,nd), sign

    def _j3_delta_bonds(self,h,sz):
        """dJ3 for each bond swap at config x: (B,nb)."""
        hc_old=h[:,self.c_idx]; szc_old=sz[:,self.c_idx]
        hc_new=h[:,self.c_src]; szc_new=sz[:,self.c_src]
        hp_old=h[:,self.p_idx]; szp_old=sz[:,self.p_idx]
        hp_new=h[:,self.p_src]; szp_new=sz[:,self.p_src]
        def t12(hc,szc):
            return (hc[...,0]*(szc[...,1]*szc[...,2]+szc[...,3]*szc[...,4]),
                    hc[...,0]*(szc[...,1]+szc[...,2])*(szc[...,3]+szc[...,4]))
        t1o,t2o=t12(hc_old,szc_old); t1n,t2n=t12(hc_new,szc_new)
        def t34(hp,szp):
            return (jnp.sum(hp,axis=-1)*(szp[...,0]*szp[...,1]+szp[...,0]*szp[...,2]
                    +szp[...,1]*szp[...,3]+szp[...,2]*szp[...,3]),
                    szp[...,0]*szp[...,1]*szp[...,2]*szp[...,3])
        t3o,t4o=t34(hp_old,szp_old); t3n,t4n=t34(hp_new,szp_new)
        w=self.w3; cm=self.c_mask[None,:,:]; pm=self.p_mask[None,:,:]
        return (w[0]*jnp.sum(cm*(t1n-t1o),axis=2)+w[1]*jnp.sum(cm*(t2n-t2o),axis=2)
                +w[2]*jnp.sum(pm*(t3n-t3o),axis=2)+w[3]*jnp.sum(pm*(t4n-t4o),axis=2))

    def _j3_close_corr(self,h,sz,dJ3):
        """corr[b,c]=dJ3_c(y_b)-dJ3_c(x) for close pairs -> (B,nb,nb) sparse scatter."""
        B=h.shape[0]
        hc_old=h[:,self.cc_idx]; szc_old=sz[:,self.cc_idx]
        hc_new=h[:,self.cc_src]; szc_new=sz[:,self.cc_src]
        hp_old=h[:,self.cp_idx]; szp_old=sz[:,self.cp_idx]
        hp_new=h[:,self.cp_src]; szp_new=sz[:,self.cp_src]
        def t12(hc,szc):
            return (hc[...,0]*(szc[...,1]*szc[...,2]+szc[...,3]*szc[...,4]),
                    hc[...,0]*(szc[...,1]+szc[...,2])*(szc[...,3]+szc[...,4]))
        t1o,t2o=t12(hc_old,szc_old); t1n,t2n=t12(hc_new,szc_new)
        def t34(hp,szp):
            return (jnp.sum(hp,axis=-1)*(szp[...,0]*szp[...,1]+szp[...,0]*szp[...,2]
                    +szp[...,1]*szp[...,3]+szp[...,2]*szp[...,3]),
                    szp[...,0]*szp[...,1]*szp[...,2]*szp[...,3])
        t3o,t4o=t34(hp_old,szp_old); t3n,t4n=t34(hp_new,szp_new)
        w=self.w3; cm=self.cc_mask[None,:,:]; pm=self.cp_mask[None,:,:]
        dJ3c_y=(w[0]*jnp.sum(cm*(t1n-t1o),axis=2)+w[1]*jnp.sum(cm*(t2n-t2o),axis=2)
                +w[2]*jnp.sum(pm*(t3n-t3o),axis=2)+w[3]*jnp.sum(pm*(t4n-t4o),axis=2))  # (B,P)
        corr=dJ3c_y-dJ3[:,self.close_c]
        out=jnp.zeros((B,self.nb,self.nb))
        out=out.at[:,self.close_b,self.close_c].set(corr)
        return out

    def bond_data(self,x):
        N=self.N; n=self.n
        nd=x[:,:N]; nu=x[:,N:]; B=x.shape[0]
        iu=jnp.argsort(-nu,axis=1,stable=True)[:,:n]
        idd=jnp.argsort(-nd,axis=1,stable=True)[:,:n]
        M=self.F[iu[:,:,None],idd[:,None,:]]
        invM=jnp.linalg.inv(M)
        Fid=jnp.take(self.F,idd,axis=1).transpose(1,0,2)
        Fiu=self.F[iu]
        G_up=Fid@invM; G_dn=invM@Fiu
        P=Fid@G_dn; Q=self.F[None,:,:]-P
        rank_up=jnp.where(nu>0.5,jnp.cumsum(nu,axis=1)-1,0).astype(jnp.int32)
        rank_dn=jnp.where(nd>0.5,jnp.cumsum(nd,axis=1)-1,0).astype(jnp.int32)
        cum_up=jnp.concatenate([jnp.zeros((B,1)),jnp.cumsum(nu,axis=1)[:,:-1]],axis=1).astype(jnp.int32)
        cum_dn=jnp.concatenate([jnp.zeros((B,1)),jnp.cumsum(nd,axis=1)[:,:-1]],axis=1).astype(jnp.int32)
        h=1-nu-nd; sz=nu-nd
        fh=h@self.Vh.T; fs=sz@self.Vs.T
        bi,bj=self.bi,self.bj
        nu_i,nu_j=nu[:,bi],nu[:,bj]; nd_i,nd_j=nd[:,bi],nd[:,bj]
        h_i,h_j=h[:,bi],h[:,bj]; sz_i,sz_j=sz[:,bi],sz[:,bj]
        dh_i=h_j-h_i; dh_j=h_i-h_j; dsz_i=sz_j-sz_i; dsz_j=sz_i-sz_j
        fh_i,fh_j=fh[:,bi],fh[:,bj]; fs_i,fs_j=fs[:,bi],fs[:,bj]
        Vh_ii=self.Vh[bi,bi][None,:]; Vh_ij=self.Vh[bi,bj][None,:]; Vh_jj=self.Vh[bj,bj][None,:]
        Vs_ii=self.Vs[bi,bi][None,:]; Vs_ij=self.Vs[bi,bj][None,:]; Vs_jj=self.Vs[bj,bj][None,:]
        dJ2=(fh_i*dh_i+fh_j*dh_j+0.5*(Vh_ii*dh_i**2+2*Vh_ij*dh_i*dh_j+Vh_jj*dh_j**2)
             +fs_i*dsz_i+fs_j*dsz_j+0.5*(Vs_ii*dsz_i**2+2*Vs_ij*dsz_i*dsz_j+Vs_jj*dsz_j**2))
        dJ3=self._j3_delta_bonds(h,sz)
        dJ=dJ2+dJ3
        sgn_dn=jnp.where((nd@self.between.T)%2==1,-1.0,1.0)
        sgn_up=jnp.where((nu@self.between.T)%2==1,-1.0,1.0)
        nt_i=nu_i+nd_i; nt_j=nu_j+nd_j
        is_exch=(nu_i*nd_j+nd_i*nu_j)>0.5
        is_hu=(nu_i*(1-nt_j)+nu_j*(1-nt_i))>0.5
        is_hd=(nd_i*(1-nt_j)+nd_j*(1-nt_i))>0.5
        kind=jnp.where(is_exch,1,jnp.where(is_hu,2,jnp.where(is_hd,3,0)))
        mel=jnp.where(is_exch,-0.5*self.J*sgn_up*sgn_dn,
              jnp.where(is_hu,-sgn_up,jnp.where(is_hd,-sgn_dn,0.0)))
        def gather2(A,rows,cols,ncols):
            return jnp.take_along_axis(A.reshape(B,-1),rows*ncols+cols,axis=1)
        o_hu=jnp.where(nu_i>0.5,bi[None,:],bj[None,:]); s_hu=jnp.where(nu_i>0.5,bj[None,:],bi[None,:])
        a_hu=jnp.take_along_axis(rank_up,o_hu,axis=1)
        det_hu=sgn_up*gather2(G_up,s_hu,a_hu,n)
        o_hd=jnp.where(nd_i>0.5,bi[None,:],bj[None,:]); s_hd=jnp.where(nd_i>0.5,bj[None,:],bi[None,:])
        b_hd=jnp.take_along_axis(rank_dn,o_hd,axis=1)
        det_hd=sgn_dn*gather2(G_dn,b_hd,s_hd,N)
        u_site=jnp.where(nu_i>0.5,bi[None,:],bj[None,:]); d_site=jnp.where(nu_i>0.5,bj[None,:],bi[None,:])
        a_ex=jnp.take_along_axis(rank_up,u_site,axis=1)
        b_ex=jnp.take_along_axis(rank_dn,d_site,axis=1)
        Gdn_T=G_dn.transpose(0,2,1)
        w=(jnp.take_along_axis(Gdn_T,u_site[:,:,None],axis=1)
           -jnp.take_along_axis(Gdn_T,d_site[:,:,None],axis=1)
           +jnp.take_along_axis(invM.transpose(0,2,1),a_ex[:,:,None],axis=1)
            *(self.F[d_site,u_site]-self.F[u_site,u_site])[:,:,None])
        u_raw_b=self.F[d_site,d_site]-self.F[u_site,d_site]
        delta=self.F[d_site,u_site]-self.F[u_site,u_site]
        invM_ba=gather2(invM,b_ex,a_ex,n)
        w_b=jnp.take_along_axis(w,b_ex[:,:,None],axis=2)[:,:,0]
        gdiff=gather2(G_up,d_site,a_ex,n)-gather2(G_up,u_site,a_ex,n)
        t11=gdiff-u_raw_b*invM_ba
        t12=(gather2(P,d_site,u_site,N)-gather2(P,d_site,d_site,N)
             -gather2(P,u_site,u_site,N)+gather2(P,u_site,d_site,N)
             +delta*gdiff-u_raw_b*w_b)
        det_ex=sgn_up*sgn_dn*((1+t11)*(1+w_b)-t12*invM_ba)
        det_ratio=jnp.where(is_exch,det_ex,jnp.where(is_hu,det_hu,jnp.where(is_hd,det_hd,1.0)))
        ratio=det_ratio*jnp.exp(dJ)
        nt=nu+nd; szz=0.5*(nu-nd)
        e_diag=self.J*jnp.sum(szz[:,bi]*szz[:,bj]-0.25*nt[:,bi]*nt[:,bj],axis=1)
        return dict(e_diag=e_diag,mel=mel,ratio=ratio,kind=kind,dJ3=dJ3,
                    G_up=G_up,G_dn=G_dn,invM=invM,Q=Q,rank_up=rank_up,rank_dn=rank_dn,
                    cum_up=cum_up,cum_dn=cum_dn,nu=nu,nd=nd,h=h,sz=sz,fh=fh,fs=fs)

    def r12(self,x):
        """Returns r1,r2,e_diag,mel,ratio. x (B,2N), keep B<=16."""
        d=self.bond_data(x)
        B=x.shape[0]; nb=self.nb
        nu,nd,h,sz=d['nu'],d['nd'],d['h'],d['sz']
        mel,ratio,e_diag=d['mel'],d['ratio'],d['e_diag']
        r1=e_diag+41.0+jnp.sum(mel*ratio,axis=1)
        nu_y=nu[:,self.perm]; nd_y=nd[:,self.perm]
        sz_y=nu_y-nd_y; nt_y=nu_y+nd_y
        bi,bj=self.bi,self.bj
        szz_y=0.5*sz_y
        e_diag_y=self.J*jnp.sum(szz_y[:,:,bi]*szz_y[:,:,bj]
                                -0.25*nt_y[:,:,bi]*nt_y[:,:,bj],axis=2)
        nu_yi=nu_y[:,:,bi]; nu_yj=nu_y[:,:,bj]; nd_yi=nd_y[:,:,bi]; nd_yj=nd_y[:,:,bj]
        sgn_up_y=jnp.where((nu_y@self.between.T)%2==1,-1.0,1.0)
        sgn_dn_y=jnp.where((nd_y@self.between.T)%2==1,-1.0,1.0)
        nt_yi=nu_yi+nd_yi; nt_yj=nu_yj+nd_yj
        is_exch=(nu_yi*nd_yj+nd_yi*nu_yj)>0.5
        is_hu=(nu_yi*(1-nt_yj)+nu_yj*(1-nt_yi))>0.5
        is_hd=(nd_yi*(1-nt_yj)+nd_yj*(1-nt_yi))>0.5
        mel_y=jnp.where(is_exch,-0.5*self.J*sgn_up_y*sgn_dn_y,
                jnp.where(is_hu,-sgn_up_y,jnp.where(is_hd,-sgn_dn_y,0.0)))
        # slot occupancies
        m=self.dedup[None,:,:,:]>0.5
        nu_slot=nu[:,self.slots]>0.5; nu_z_slot=nu[:,self.slot_src]>0.5
        nd_slot=nd[:,self.slots]>0.5; nd_z_slot=nd[:,self.slot_src]>0.5
        def extract(rem,add):
            # rem/add (B,nb,nb,4) bool -> removed sites, added sites (B,nb,nb,2) ascending, count
            def first_two(mask):
                pos=jnp.cumsum(mask.astype(jnp.int32),axis=-1)
                s0=jnp.sum(jnp.where(mask&(pos==1),self.slots[None],0),axis=-1)
                s1=jnp.sum(jnp.where(mask&(pos==2),self.slots[None],0),axis=-1)
                cnt=jnp.sum(mask.astype(jnp.int32),axis=-1)
                lo=jnp.minimum(s0,s1); hi=jnp.maximum(s0,s1)
                # if cnt<2, second slot invalid; keep lo=s0 when cnt==1
                first=jnp.where(cnt>=2,lo,s0); second=jnp.where(cnt>=2,hi,s1)
                return jnp.stack([first,second],axis=-1),cnt
            rem_sites,cnt=first_two(rem)
            add_sites,_=first_two(add)
            return rem_sites,add_sites,cnt
        A_site,S,k_up=extract(m&nu_slot&~nu_z_slot, m&~nu_slot&nu_z_slot)
        B_site,T,k_dn=extract(m&nd_slot&~nd_z_slot, m&~nd_slot&nd_z_slot)
        def gather_rank(rank,sites):
            return jnp.take_along_axis(rank[:,None,None,:],sites,axis=3)
        A=gather_rank(d['rank_up'],A_site); Bset=gather_rank(d['rank_dn'],B_site)
        # rank_U'(S_i)=cum_up[S_i]-#{removed<S_i}+i (added ascending, i valid slots before)
        cumS=gather_rank(d['cum_up'],S); cumT=gather_rank(d['cum_dn'],T)
        rem_before_S=jnp.sum((A_site[:,:,:,:,None]<S[:,:,:,None,:])
                             &(jnp.arange(2)[None,None,None,:,None]<k_up[:,:,:,None,None]),axis=3)
        rem_before_T=jnp.sum((B_site[:,:,:,:,None]<T[:,:,:,None,:])
                             &(jnp.arange(2)[None,None,None,:,None]<k_dn[:,:,:,None,None]),axis=3)
        rS=cumS-rem_before_S+jnp.arange(2)[None,None,None,:]
        rT=cumT-rem_before_T+jnp.arange(2)[None,None,None,:]
        valid_up=jnp.arange(2)[None,None,None,:]<k_up[...,None]
        valid_dn=jnp.arange(2)[None,None,None,:]<k_dn[...,None]
        sign_exp=(jnp.sum(jnp.where(valid_up,A+rS,0),axis=-1)
                  +jnp.sum(jnp.where(valid_dn,Bset+rT,0),axis=-1))
        sign=jnp.where(sign_exp%2==1,-1.0,1.0)
        bb=jnp.arange(B)[:,None,None,None,None]
        def blk(Mat,rows,cols):
            return Mat[bb,jnp.broadcast_to(rows[:,:,:,:,None],(B,nb,nb,2,2)),
                       jnp.broadcast_to(cols[:,:,:,None,:],(B,nb,nb,2,2))]
        blk_Gup=blk(d['G_up'],S,A); blk_Q=blk(d['Q'],S,T)
        blk_inv=blk(d['invM'],Bset,A); blk_Gdn=blk(d['G_dn'],Bset,T)
        M4=jnp.concatenate([jnp.concatenate([blk_Gup,blk_Q],axis=-1),
                            jnp.concatenate([-blk_inv,blk_Gdn],axis=-1)],axis=-2)
        row_valid=jnp.concatenate([valid_up,valid_dn],axis=-1)
        M4=jnp.where(row_valid[..., :,None]&row_valid[...,None,:],M4,
                     jnp.eye(4)[None,None,None,:,:])
        det_ratio=sign*det4(M4)
        dh=h[:,self.slot_src]-h[:,self.slots]
        dsz=sz[:,self.slot_src]-sz[:,self.slots]
        fh_slot=d['fh'][:,self.slots]; fs_slot=d['fs'][:,self.slots]
        mm=self.dedup[None,:,:,:]
        dJ2=(jnp.sum(mm*(dh*fh_slot+dsz*fs_slot),axis=-1)
             +0.5*jnp.einsum('xykl,bxyk,bxyl->bxy',self.Vh_slots,mm*dh,mm*dh)
             +0.5*jnp.einsum('xykl,bxyk,bxyl->bxy',self.Vs_slots,mm*dsz,mm*dsz))
        dJ3_pair=(d['dJ3'][:,:,None]+d['dJ3'][:,None,:]
                  +self._j3_close_corr(h,sz,d['dJ3']))
        ratio_bc=det_ratio*jnp.exp(dJ2+dJ3_pair)
        r2=((e_diag+41.0)*r1
            +jnp.sum(mel*ratio*(e_diag_y+41.0),axis=1)
            +jnp.sum(mel[:,:,None]*mel_y*ratio_bc,axis=(1,2)))
        # T/W split: kind 1=exchange (W off-diag), 2/3=hop (T); e_diag is W diag.
        # is_exch/is_hu/is_hd here refer to second bond c at y_b.
        hop_b=((d['kind']==2)|(d['kind']==3)).astype(jnp.float64)
        ex_b=(d['kind']==1).astype(jnp.float64)
        hop_y=(is_hu|is_hd).astype(jnp.float64)
        ex_y=is_exch.astype(jnp.float64)
        t1=jnp.sum(mel*ratio*hop_b,axis=1)
        w1=e_diag+jnp.sum(mel*ratio*ex_b,axis=1)
        pair=mel[:,:,None]*mel_y*ratio_bc
        t2=jnp.sum(pair*hop_b[:,:,None]*hop_y,axis=(1,2))
        tw=(e_diag*t1+jnp.sum(mel*ratio*hop_b*e_diag_y,axis=1)
            +jnp.sum(pair*(hop_b[:,:,None]*ex_y+ex_b[:,:,None]*hop_y),axis=(1,2)))
        w2=(e_diag*w1+jnp.sum(mel*ratio*ex_b*e_diag_y,axis=1)
            +jnp.sum(pair*ex_b[:,:,None]*ex_y,axis=(1,2)))
        phi=jnp.stack([jnp.ones_like(t1),t1,w1,t2,tw,w2],axis=1)
        return r1,r2,e_diag,mel,ratio,phi

def r12_chunked(fast,r12_jit,x,chunk=16):
    """x (B,2N) numpy/jax -> concatenated r1,r2,e_diag,mel,ratio (numpy)."""
    outs=[[] for _ in range(5)]
    for s in range(0,len(x),chunk):
        xb=jnp.asarray(x[s:s+chunk])
        if xb.shape[0]<chunk:
            pad=jnp.repeat(xb[-1:],chunk-xb.shape[0],axis=0)
            xb=jnp.concatenate([xb,pad],axis=0)
            res=r12_jit(xb)[:5]
            for i,v in enumerate(res): outs[i].append(np.asarray(v)[:len(x)-s])
        else:
            res=r12_jit(xb)[:5]
            for i,v in enumerate(res): outs[i].append(np.asarray(v))
    return [np.concatenate(o,axis=0) for o in outs]

class TJBasis(nn.Module):
    L: int = 8
    J: float = 0.4
    n_up: int = 28
    @nn.compact
    def __call__(self, x):
        x=jnp.asarray(x,dtype=jnp.float64)
        single=(x.ndim==1)
        if single: x=x[None,:]
        params={}
        for name,shape in [('f_trans',(64,)),('f_af',(64,)),('f_stripe',(64,)),
                           ('v_hole',(15,)),('v_spin',(15,)),('w3_body',(4,))]:
            params[name]=self.param(name,nn.initializers.zeros,shape,jnp.float64)
        coeffs=self.param('coeffs',nn.initializers.zeros,(6,),jnp.float64)
        base=FastBase(self.L,self.J,params,self.n_up)
        la,sign=base.logpsi(x)
        # chunk to bound memory under verifier batching
        def chunk_r12(xx):
            _,_,_,_,_,phi=base.r12(xx)
            return phi@coeffs
        B=x.shape[0]; chunk=16
        if B<=chunk:
            R=chunk_r12(x)
        else:
            nfull=(B//chunk)*chunk
            Rs=[chunk_r12(x[s:s+chunk]) for s in range(0,nfull,chunk)]
            if nfull<B:
                tail=x[nfull:]
                pad=jnp.repeat(tail[-1:],chunk-tail.shape[0],axis=0)
                Rs.append(chunk_r12(jnp.concatenate([tail,pad],axis=0))[:tail.shape[0]])
            R=jnp.concatenate(Rs,axis=0)
        out=la+jnp.log(jnp.abs(R))+1j*jnp.pi*(sign*R<0)
        return out[0] if single else out

def build(inst=None):
    return TJBasis()

# backwards-compatible alias
def build_two_ls(inst=None):
    return TJBasis()
