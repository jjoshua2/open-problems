import json
from pathlib import Path
from fractions import Fraction as F
p=Path('../j025_triplet_precision_author')
m=json.load(open('moments.json'));a=json.load(open(p/'moments.json'));s=json.load(open('score.json'));r=json.load(open(p/'result.json'))
full={}
for v in m:
 k=v['label'];w=a[k]
 assert v['N']==w['N'] and v['H']==w['M'] and v['H2']==w['S'] and v['links']==w['flips'] and v['words']==w['words']
 assert int(v['N'])*int(v['H2'])-int(v['H'])**2==int(w['varianceNumerator'])
 ours=[(int(i),q,y)for i,q,y in (line.split() for line in open('full-'+k+'.tsv'))];theirs=[tuple(x)for x in json.load(open(p/('full-'+k+'.json')))]
 assert ours==theirs;full[k]=ours
 b=s[k];t=r[k]
 assert F(b['L'])==F(t['exact_lower']) and F(b['U'])==F(t['exact_upper']) and F(b['mu'])==F(t['mean']) and F(b['variance'])==F(t['variance'])
 assert b['ticks']==t['ticks'] and F(b['width'])==F(t['width']) and F(b['closure'])==F(t['closure'])
 assert b['fp32'][:2]==t['fp32'] and b['unique']==t['unique_fp32']
 assert [F(x,10**15)*4 for x in b['ticks']]==list(map(F,t['raw_pauli']))
 assert [F(x,10**15)/16 for x in b['ticks']]==list(map(F,t['site']))
 print(k,'all12870 full q,Hq rows, rational mean/variance/Temple, ticks and binary32 match')
ov=sum(int(a[1])*int(t[1])for a,t in zip(full['A'],full['T']))
cross=sum(int(a[1])*int(t[2])for a,t in zip(full['A'],full['T']))
assert ov==cross==0 and a!=None
assert r['gap']['ticks']==[s['T']['ticks'][0]-s['A']['ticks'][1],s['T']['ticks'][1]-s['A']['ticks'][0]]
assert r['gap']['ticks'][0]<=s['gap']['ticks'][0] and r['gap']['ticks'][1]>=s['gap']['ticks'][1]
assert r['gap']['fp32']==s['gap']['fp32'][:2] and r['gap']['unique_fp32']
assert F(r['gap']['next_distinct_separation'])==F(-8978,1000)-F(s['T']['ticks'][1],10**15)
assert r['primary']==s['primary']==True and r['stretch']==s['stretch']==True
print('gap exact Temple raw endpoints give one-tick stronger lower than author subtraction of outward endpoints; both rigorous, same FP32')
print('conservative author gap ticks',r['gap']['ticks'],'peer direct rational gap ticks',s['gap']['ticks'])
print('exact cross overlap and H matrix element zero; primary/stretch match')
own=json.load(open('psd.json'))['rows'];auth=json.load(open(p/'replay-output.json'));assert own==auth and len(own)==39
print('all39 exact prior PSD replay receipts identical')
