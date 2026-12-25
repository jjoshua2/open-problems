# Rebuild only the metadata consumed by the official library index generator from its
# existing output. Require exact baseline roundtrip and actual source directory names.
# No manual index splice; no claims about full library link validation.
import lib,re,json
from pathlib import Path
s=Path('INDEX.old').read_text();names=json.load(open('names.json'));ds={};group=None;target=None
for line in s.splitlines():
 if line.startswith('## '):group=line[3:];target=None
 if line.startswith('| ['):
  cells=[v.strip().replace(r'\|','|') for v in re.split(r'(?<!\\)\|',line)[1:-1]]
  mat=re.fullmatch(r'\[(.*)\]\(([^/]+)/([^/]+)\.md\)',cells[0]);assert mat,line
  title,kind,id=mat.groups();m=dict(title=title)
  fields={'formulas':['origin','status','models','experiments'],'ideas':['state','models','experiments'],'code':['kind','author','licence','models'],'papers':['year','models','energy_kind','comparable','read']}[kind]
  assert len(fields)==len(cells)-1,(line,cells)
  for f,v in zip(fields,cells[1:]):m[f]=v
  if m.get('experiments','').endswith(' …'):m['experiments']=m['experiments'][:-2]+', EXTRA'
  ds[(kind,id)]=dict(kind=kind,id=id,meta=m)
 if group=='Ideas that could carry over to another problem' and line.startswith('**To '):
  target=line[5:-3]
 if group=='Ideas that could carry over to another problem' and line.startswith('- ['):
  mat=re.match(r'- \[(.*?)\]\(ideas/(.*?)\.md\) \((.*)\)',line);assert mat,line
  _,id,tail=mat.groups();m=ds['ideas',id]['meta'];m['carries_to']=(', '.join(filter(None,[m.get('carries_to',''),target])))
  m['carry_tried']=tail.split('; carried over: ')[-1] if '; carried over: ' in tail else 'no'
 if group=='Formulas that disagree with their paper or code' and line.startswith('- ['):
  # mismatch bullets precede formula table; collect later
  pass
for line in s.splitlines():
 if line.startswith('- [') and '](' in line and '.md): ' in line:
  ma=re.match(r'- \[.*?\]\(formulas/(.*?)\.md\): (.*)',line)
  if ma:
   id,note=ma.groups();ds['formulas',id]['meta']['checked_how']=note.replace(r'\|','|')
assert {k:sorted(id for kind,id in ds if kind==k) for k in names}=={k:sorted(v) for k,v in names.items()}
rows=[ds[(k,i)] for k in lib.NEED for i in sorted(names[k],key=lambda x:x+'.md')]
lib.index(rows)
assert Path('INDEX.md').read_bytes()==Path('INDEX.old').read_bytes(),'old generator roundtrip failed'
new=lib.load();assert len(new)==1
bad=lib.check(new);assert not bad,bad
rows+=new;rows.sort(key=lambda e:(list(lib.NEED).index(e['kind']),e['id']+'.md'))
lib.index(rows)
print('Exact old generator roundtrip. Official index generated with new valid entry, all old source filenames match.')
