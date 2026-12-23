"""Fraction of the variational error that survives a fixed-node projection, for states with both energies and an exact answer."""
import sys
from groups import *
import re
if __name__=='__main__':
    print('t-J 26 sites: error left after fixed node, for the paired state with antiferromagnetic field (P) and without (R)')
    for i in sorted(byid):
        if not i.startswith('tJ/square_26'): continue
        rr=byid[i]; N=26; ex=[r for r in rr if r['bt']=='exact'][0]['E']/N
        d={}
        for r in rr:
            if 'Lugas' not in str(r['ref']) or r['bt']=='exact': continue
            t=str(r['detail'])
            if 'finite-difference' in t: d['fd']=r['E']/N; continue
            k='R' if r['ansatz']=='RVB' else 'P'
            d[('V' if r['method']=='VMC' else 'F')+k]=r['E']/N
        f={k:(d['F'+k]-ex)/(d['V'+k]-ex) for k in 'PR'}
        D=(d['VR']-d['VP'],d['FR']-d['FP'])
        print('%-28s errVMC P %.4f R %.4f | left P %.3f R %.3f | difference R-P: VMC %.5f FN %.5f ratio %.3f | finite-difference estimate left %.3f'%(i,d['VP']-ex,d['VR']-ex,f['P'],f['R'],*D,D[1]/D[0],(d['fd']-ex)/(d['VP']-ex)))
