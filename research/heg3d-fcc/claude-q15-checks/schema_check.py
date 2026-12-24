import json,yaml,glob,jsonschema,os
s=json.load(open('/home/claude/open-problems/schema/metadata.schema.json'))
for f in sorted(glob.glob('/home/claude/q15/out/submissions/HEG3D/*/*/metadata.yaml')):
    m=yaml.safe_load(open(f)); m['date']=str(m['date']); e=list(jsonschema.Draft202012Validator(s).iter_errors(m)); d=os.path.dirname(f); print(m['instance'],m['energy_per_site'],m['sigma_per_site'],'schema','ok' if not e else [x.message for x in e],'path ok' if m['instance'] in f else 'PATH?',sorted(os.listdir(d)),max(os.path.getsize(d+'/'+x) for x in os.listdir(d)))
