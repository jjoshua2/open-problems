"""Parameter block of pair26.cpp (upstream #42); shells, triples and constants come from the entry's own modules."""
import numpy as np, ctypes as C, importlib.util, sys, os
from par import build,fill,ushape,HERE,d,i
class Par(C.Structure): _fields_=[('L',d),('rs',d),('Lc',d),('off',d),('sp',d*6*2),('u',d*9*2),('eta',d*8*2)]+[(k,d*5*3) for k in ('tw','pp','aa','pa','xw','bs','q4')]+[('s2',d*9*3),
  ('Wn',d*8*8),('bn',d*8),('We',d*8*6),('be',d*8),('ebf',d*8),('nbs',d*8),('nbo',d*8),('nJ',d*8),('eJ',d*8),('ng',i),('g',d*2*64),('gp',d*64),('gs',d*64),('gc',d*2*64),('gz',d*2*64),
  ('nb',i),('nt',i),('bq',d*2*32),('tr',i*400*3),('tc',d*400),('she',d*8*4),('nk',i),('kq',d*2*64),('ks',i*64),('bcs',d*6),('g1',d),('gx',d*3),('pg',d*8),('psh',d*8),
  ('sw',d*4),('s4',d*5),('s5',d*3),('bf',d*2),('en',d*8),('ee',d*8),('pw',d*2),('pa2',d*2)]
def iset(a,v): v=np.ascontiguousarray(v,dtype=np.int32);C.memmove(a,v.ctypes.data,v.nbytes)
def pair26(info,inst,p):
    D=os.path.dirname(f"{HERE}/../{info['file']}");sys.path.insert(0,D);import base_agp as B,features_ext as FE
    import json;assert not os.path.exists(D+'/ext_families.json') or json.load(open(D+'/ext_families.json'))==['xwidth','bispec','quartic']
    P=Par();n=26;P.rs=rs=float(inst['params']['rs']);P.L=L=float(np.sqrt(np.pi*n)*rs);Lc=P.Lc=L/2;P.off=12*np.log(2.);k0=2*np.pi/L
    fill(P.sp,np.stack([p['ode_s_par'],p['ode_s_anti']]));fill(P.u,np.stack([ushape(p['u_par'],1/3,Lc),ushape(p['u_anti'],1.,Lc)]));fill(P.eta,np.stack([p['eta_par'],p['eta_anti']]))
    c=p['c3'];fill(P.tw,-c[:15].reshape(3,5)/n);s=c[15:].reshape(3,5,3);fill(P.pp,-s[:,:,0]/n);fill(P.aa,-s[:,:,1]/n);fill(P.pa,-2*s[:,:,2]/n)
    e=p['cext'].reshape(3,3,5);MS=(1,2,3,4,6);sat=lambda m,w:FE.sat_scale(m,FE.WS[w]);fill(P.xw,np.array([[-e[0,a,b]/(n*sat(m,w1)*sat(m,w2)) for b,m in enumerate(MS)] for a,(w1,w2) in enumerate(FE.W_PAIRS)]));fill(P.bs,-e[1]/n);fill(P.q4,-e[2]/n);fill(P.s2,np.array([[sat(m,w)**2 for m in MS] for w in range(3)]))
    for a,b in (('Wn','nn_Wn'),('bn','nn_bn'),('We','nn_We'),('be','nn_be'),('ebf','nn_w_ebf'),('nbs','nn_w_nbf_s'),('nbo','nn_w_nbf_o'),('nJ','nn_w_nJ'),('eJ','nn_w_eJ'),('she','agp_sh_env'),('bcs','agp_bcs'),('gx','agp_g_ext'),('pg','agp_pair_g'),('psh','agp_pair_s'),
                ('sw','smagp_w'),('s4','magp_s4'),('s5','magp_s5'),('bf','magp_bf6'),('en','magp_env7_n'),('ee','magp_env7_e'),('pw','pf_w'),('pa2','pf_amp')): fill(getattr(P,a),p[b])
    P.g1=float(p['agp_g1'][0]);sh=B._g_shells_2d(L,8);G=[(g,s) for s,gs in enumerate(sh) for g in gs];P.ng=len(G);g=np.array([a for a,_ in G]);s=np.array([b for _,b in G]);fill(P.g,np.rint(g/k0));pad=lambda v:np.r_[v,np.zeros(8-len(v))]
    fill(P.gp,pad(p['p'])[s]);fill(P.gs,pad(p['spin_sf'])[s]/n);fill(P.gc,(p['col_bf_c'][s]*rs*rs)[:,None]*g);fill(P.gz,(p['col_bf_s'][s]*rs*rs)[:,None]*g)
    bq,tr=B._bisp_ccc8_triples_2d(L);P.nb=len(bq);fill(P.bq,np.rint(bq/k0));T=np.concatenate(tr);w=np.concatenate([np.full(len(t),p['bisp_ccc8'][a]/len(t)/n**1.5) for a,t in enumerate(tr)]);P.nt=len(T);assert P.nt<=400;f=np.zeros((3,400),np.int32);f[:,:len(T)]=T.T;iset(P.tr,f);fill(P.tc,w)
    ks=[x for x in B._fs_shells_grouped(13,L) if x is not None]+B._above_fs_shells(13,L,6);K=[(g,a) for a,gs in enumerate(ks) for g in gs];P.nk=len(K);assert len(ks)==9 and P.nk<=64;fill(P.kq,np.rint(np.array([g for g,_ in K])/k0))
    for a,(_,b) in enumerate(K): P.ks[a]=b
    return P,build(26,13,'pair26.cpp')
