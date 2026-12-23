import json,glob,os
rows=[]
for f in sorted(glob.glob("/home/hatch/workspace/qmbl-research/research/heg2d-rs50/neural/HEG2D-size/wave_results/*.json")):
 if 'validation' in f: continue
 d=json.load(open(f)); vt=d.get('vs_third',{})
 def g(k):
  v=vt.get(k,{}).get('value'); return v
 rows.append(dict(file=os.path.basename(f),cell=d['cell'],tag=d['tag'],neutral=g('neutral'),flat=g('flat'),normal=g('normal')))
for r in rows: print(r)
json.dump(rows,open('/home/hatch/workspace/qmbl-o21-spinmatched/results.json','w'),indent=1)
