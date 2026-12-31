#!/usr/bin/env python3
"""Markdown table from floors2d.csv."""
import csv,os,collections
R=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); rows=list(csv.DictReader(open(R+'/floors2d.csv'))); d=collections.defaultdict(list)
for r in rows: s=r['instance'].split('_'); d[(float(s[-1]),'polarised' if s[4]=='0' else 'unpolarised')].append(r)
def rng(v,fmt): v=[x for x in v if x is not None]; return fmt%min(v) if fmt%min(v)==fmt%max(v) else (fmt+" to "+fmt)%(min(v),max(v))
num=lambda s:float(s.strip('%')) if s else None
print("| rs | cells | registered floor × rs | new floor × rs | best energy × rs | gap before | gap now |\n|---|---|---|---|---|---|---|")
for k in sorted(d):
    v=d[k]; f=lambda c:[k[0]*float(r[c]) for r in v if r[c]]; print("| %g %s | %d | %s | %s | %s | %s%% | %s%% |"%(k[0],k[1],len(v),rng(f('registered'),"%.4f"),rng(f('floor'),"%.4f"),rng(f('best_energy'),"%.4f"),rng([num(r['gap_registered']) for r in v],"%.1f"),rng([num(r['gap']) for r in v],"%.1f")))
