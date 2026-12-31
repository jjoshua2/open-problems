#!/usr/bin/env python3
"""Markdown tables from floors.csv."""
import csv,os,collections
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); rows=list(csv.DictReader(open(R+'/floors.csv'))); d=collections.defaultdict(list)
for r in rows: d[float(r['instance'].split('_')[-1])].append(r)
num=lambda s:float(s.strip('%')) if s else None
def rng(v,fmt="%.1f"):
    v=[x for x in v if x is not None]
    return "-" if not v else (fmt%min(v) if fmt%min(v)==fmt%max(v) else (fmt+" to "+fmt)%(min(v),max(v)))
pc=lambda v:"-" if all(x is None for x in v) else rng(v)+"%"
print("| rs | cells | had no floor | registered floor × rs | new floor × rs | best energy × rs | gap before | gap now |\n|---|---|---|---|---|---|---|---|")
for rs in sorted(d):
    v=d[rs]; f=lambda k:[None if not r[k] else rs*float(r[k]) for r in v]
    print("| %g | %d | %d | %s | %s | %s | %s | %s |"%(rs,len(v),sum(r['better']=='new' for r in v),rng(f('registered'),"%.4f"),rng(f('floor'),"%.4f"),rng(f('best_energy'),"%.4f"),pc([num(r['gap_registered']) for r in v]),pc([num(r['gap']) for r in v])))
print("\n| cell | registered | new floor | best energy | gap before | gap now |\n|---|---|---|---|---|---|")
for i in ('sc_162_P_81_81_20','fcc_226_P_113_113_30','fcc_274_P_137_137_30','rect-3x3x2_36_P_18_18_30','fcc_226_P_113_113_50','sc_54_P_27_27_50','sc_7_P_7_0_50','fcc_226_P_113_113_70','bcc_64_P_32_32_80','rect-3x3x2_36_P_18_18_87','fcc_226_P_113_113_100','bcc_64_P_32_32_100','bcc_512_P_512_0_100','sc_14_P_7_7_100','sc_128_P_64_64_110','bcc_512_P_256_256_125','sc_128_P_64_64_200'):
    for r in rows:
        if r['instance']=='HEG3D/'+i or r['instance']=='HEG3D/'+i+'.0': print("| %s | %s | %s | %s | %s | %s |"%(i,r['registered'] or 'none',r['floor'],r['best_energy'][:10],r['gap_registered'] or '-',r['gap'] or '-'))
