"""offline self-consistency: loop.py in.pkl out.pkl D P K cycles outer fitsteps [cut]"""
from off import *
def couplings(S,G,W=8):
    """effective strings of row zero, averaged over the mirror"""
    e,ops=S.effective(G); out={}; rev=lambda c: tuple(sorted(4*W-1-x for x in c))
    for c,O in ops.items():
        if min(c)>=W: continue
        n=len(c); O=(O+mirror_density(ops[rev(c)],n))/2
        for p,x in old.coefs(O,n).items():
            if abs(x)>1e-9: k=tuple((s,a,K) for s,(a,K) in zip(c,p)); out[k]=out.get(k,0.)+x
    return out
def save(s,strings,th,out,E): pickle.dump(dict(A=s.A,C=s.C,strings=strings,th=th,E=E),open(out,'wb'))
if __name__=='__main__':
    fin,fout=sys.argv[1:3]; D,p,K,cyc,outer,fs=map(int,sys.argv[3:9]); cut=float(sys.argv[9]) if len(sys.argv)>9 else .03; t0=time.time(); d=pickle.load(open(fin,'rb')); st,th=d['strings'],d['th']; Q,w,l=build(8,st,cut=cut); s=Half(Q,8,28); s.start(d['A'],d['C']); s.middle(12)
    for it in range(outer):
        z=evaluate(s,th,fs); th=z['th']; st=couplings(z['S'],z['G']); print(fout,'round',it,'size',s.size(16),'E %.6f -> %.6f'%(z['E0'],z['E']),'rows %.4f seam %.4f'%(z['rows'],z['seam']),'err %.0e %.0e'%z['err'],'%.0fs'%(time.time()-t0),flush=True); save(s,st,th,fout,z['E'])
        Q,w,l=build(8,st,cut=cut); s.Q=Q; s.start(s.A,s.C)
        for i in range(cyc): x=s.cycle(D,p,K)
    z=evaluate(s,th,fs); print(fout,'end size',s.size(16),'E %.6f -> %.6f'%(z['E0'],z['E']),'widths',max(w),'lost %.1e'%l,'%.0fs'%(time.time()-t0),flush=True); save(s,couplings(z['S'],z['G']),z['th'],fout,z['E'])
