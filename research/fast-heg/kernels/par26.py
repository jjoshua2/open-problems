"""Parameter block of flow26.cpp (upstream #15); every constant is read from the entry's own module."""
import numpy as np, ctypes as C, importlib.util, re
from par import build,fill,HERE,d,i
class Tri(C.Structure): _fields_=[('nm',i),('nt',i),('q',d*2*200),('sg',d*26*200),('ix',i*2100*3),('w',d*2100)]
class Par(C.Structure): _fields_=[('L',d),('M4',d*6),('M3',d*6),('P3',d*6),('sq3',d),('A0',d),('A1',d),('C0',d),('C1',d),('nq',i),('fq',d*2*64),('nabc',i),('abc',i*44*3),('fw',d*44),
  ('ng',i),('g',d*2*64),('pv',d*2*64),('pr',d*64),('ps',d*64),('uc',d*9*2),('ec',d*8*2),('p16',d),('w',d*64*12),('bb',d*64),('a',d*64),('bc',d*9*6),('theta',d*6*6),('proj',d*8*12),('bias',d*8),
  ('time',d),('len',d),('al',d),('nl',i),('lq',d*2*64),('lw',d*64),('kv',d*2*6),('t0',Tri),('t1',Tri)]
def iset(a,v):
    v=np.ascontiguousarray(v,dtype=np.int32);C.memmove(a,v.ctypes.data,v.nbytes)
def flow26(info,inst,p):
    f=f"{HERE}/../{info['file']}";src=open(f).read();sp=importlib.util.spec_from_file_location('s26',f);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);P=Par()
    P.L=L=float(50*np.sqrt(26*np.pi));fill(P.M4,m.MOTION);fill(P.M3,m.compact_MOTION);fill(P.P3,m.compact_PAIR);P.sq3=m.compact_SQUARED;P.A0,P.A1,P.C0,P.C1=m.A0,m.A1,m.C0,m.C1
    assert (m.STEPS,m.compact_STEPS,m.DEPTH,m.BETA)==(8,3,8,2.) and m.RADII==[.65,1.,1.6,2.5,4.,6.5]
    P.nq=len(m.FLOW_Q);fill(P.fq,np.array(m.FLOW_Q));abc=np.array(m.FLOW_ABC);P.nabc=abc.shape[1];iset(P.abc,abc);fill(P.fw,np.array(m.FLOW_FACTORS)*p['triad_flow'][np.array(m.FLOW_IDS)]/18)
    sh=(1,2,4,5,8,9,10,13);q=np.array([(a,b) for a in range(-4,5) for b in range(-4,5) if a*a+b*b in sh and (a>0 or (a==0 and b>0))]);s=np.array([sh.index(a*a+b*b) for a,b in q]);P.ng=len(q);fill(P.g,q)
    fill(P.pv,q/np.linalg.norm(q,axis=1)[:,None]*(p['flow'][s]/np.bincount(s)[s])[:,None]);fill(P.pr,p['p'][s]);fill(P.ps,p['p'][8+s]);P.p16=float(p['p'][16])
    for k,a in (('uc','uc'),('ec','ec'),('w','w'),('bb','bb'),('a','a'),('bc','bc'),('proj','proj'),('bias','bias')): fill(getattr(P,k),p[a])
    th=np.zeros((6,6));th[np.triu_indices(6)]=p['theta'];fill(P.theta,th)
    P.time=m.TIME;P.len=m.LENGTH;P.al=m.LENGTH/(m.WIDTH*np.sqrt(m.TIME))
    lq=np.array(eval(re.search(r'phase=x@j\.asarray\((\[\[.*?\]\])\)',src)[1]))/(2*np.pi);lq=np.rint(lq);lq=lq if lq.shape[1]==2 else lq.T;lw=np.array(eval(re.search(r'long=\(rho2-26\.\)@j\.asarray\((\[.*?\])\)',src)[1]))
    assert len(lw)==len(lq)<=64 and abs(lq).max()<=6,(lq.shape,lw.shape);P.nl=len(lq);fill(P.lq,lq);fill(P.lw,lw)
    fill(P.kv,2*np.pi*np.array([(0,1),(1,0),(1,-1),(1,1),(0,2),(2,0)],float))
    for T,w in ((P.t0,p['triad']),(P.t1,p['charge_delta'])):
        k,sg,ix,idx,sc=m.TABLES[len(w)];T.nm=len(k);ix=np.array(ix);T.nt=ix.shape[1];fill(T.q,np.array(k));sg=np.array(sg).T;fill(T.sg,sg);full=np.zeros((3,2100),np.int32);full[:,:T.nt]=np.where(ix<0,T.nm,ix);iset(T.ix,full);fill(T.w,w[np.array(idx)]*np.array(sc))
    return P,build(26,13,'flow26.cpp')
