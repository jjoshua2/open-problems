import sys
from groups import *
PJ=('FN-GFMC','DMC','FN-DMC','LRDMC','FN-LRDMC','GFMC')
def groups_():
    for i,rr in byid.items():
        g=collections.defaultdict(lambda: collections.defaultdict(list))
        for r in rr:
            if r['bt'] in('exact',) : continue
            if r['method']=='VMC' and r['bt']!='variational': continue
            if r['method'] in PJ and r['bt']=='extrapolated': continue
            g[str(r['ref'])[:70]][r['method']].append(r)
        for ref,m in g.items():
            p=[x for k in m if k in PJ for x in m[k]]
            if m.get('VMC') and p: yield i,ref,m['VMC'],p
if __name__=='__main__':
    pat=sys.argv[1]
    for i,ref,v,p in groups_():
        if not i.startswith(pat): continue
        N=byid[i][0]['N']; ex=[r['E']/N for r in byid[i] if r['bt']=='exact']
        print(i,'|',ref[:45],'| exact','%.6f'%ex[0] if ex else '-')
        for t,l in(('V',v),('F',p)):
            for r in sorted(l,key=lambda r:r['E'])[:8]: print('    %s %.6f %s | %s | %s'%(t,r['E']/N,'(%.1e)'%(r['s']/N) if r['s'] else '',str(r['ansatz'])[:28],str(r['detail'])[:110]))
