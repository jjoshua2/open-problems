import json,re
m=json.load(open('meta.json'))
def f(t,k):
    x=re.search(r'^\s*'+k+r':\s*(.*?)\s*$',t,re.M)
    return x.group(1).split(' #')[0].strip().strip('"') if x else None
rows=[]
for r in m:
    t=r['meta']
    if 'jjoshua2' not in r['path']: continue
    d={k:f(t,k) for k in 'instance energy_per_site sigma_per_site samples framework entry_point build code_url checkpoint_url checkpoint_sha256 notes'.split()}
    d['pr']=r['pr'];d['path']=r['path'];rows.append(d)
json.dump(rows,open('rows.json','w'),indent=1)
if __name__=='__main__':
    for d in sorted(rows,key=lambda d:(d['instance'],d['pr'])):
        c=re.search(r'jjoshua2/([\w-]+)/tree/([^/]+)/(.*)',d['code_url'] or '')
        print(d['pr'],d['instance'],d['energy_per_site'],d['sigma_per_site'],d['samples'],d['framework'],d['entry_point'],(c.group(1)+'@'+c.group(2)[:8]+' '+c.group(3)) if c else d['code_url'],'| ck',(d['checkpoint_url'] or '')[-60:])
