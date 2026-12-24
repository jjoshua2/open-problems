import re,json,glob
j={}
for f in sorted(glob.glob('runs/kc_*.txt')):
    t=open(f).read(); a=re.search(r'logpsi rel diff (\S+) sampler value (\S+) drift .*moves (\S+)',t); e=re.search(r'revrev.*: E (\S+) lap (\S+) grad (\S+)',t)
    if not e: print(f,'unfinished'); continue
    r=max(float(a[1]),float(a[2])); assert r<1e-12 and float(e[1])<1e-2 and float(a[3])<1e-8,t
    j[f[8:-4]]=[f'{r:.1e}',e[1]]; print(f[8:-4],j[f[8:-4]],'lap',e[2],'drift',a[3])
json.dump(j,open('runs/kcheck.json','w'))
