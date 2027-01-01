"""Exact, externally pinned individual case schema and observed receipt validation."""
import hashlib,json
from exact_math import req,strict_json,Invalid
IDS=('DILATION_AND_RESERVE','SOURCE_ENDPOINT_AND_ARCHIVE','SCALE_AND_TICK','CHORD_AND_MIXED','ANGULAR_SPIN_AND_CODIM1','COM_AND_M4','EXTERIOR_AND_POLE','CONTROL_COMPLETENESS/LAUNCH')
def load_schema(raw,external_sha):
 req(type(raw)is bytes and type(external_sha)is str and hashlib.sha256(raw).hexdigest()==external_sha,'schema-digest')
 s=strict_json(raw)
 req(type(s)is dict and set(s)=={'schema_version','groups'} and type(s['schema_version'])is int and s['schema_version']==1,'schema-fields')
 req(type(s['groups'])is list and all(type(g)is dict and set(g)=={'id','cases'} for g in s['groups']),'schema-group-fields')
 req(tuple(g['id']for g in s['groups'])==IDS,'schema-group-order')
 for g in s['groups']:
  cs=g['cases'];req(type(cs)is list and cs,'schema-empty-group')
  names=[]
  for c in cs:
   req(type(c)is dict and type(c.get('name'))is str and c['name'] and c.get('kind')in ('positive','negative'),'schema-case-fields')
   req(set(c)==({'name','kind'} if c['kind']=='positive' else {'name','kind','expected'}),'schema-case-fields')
   if c['kind']=='negative':req(type(c['expected'])is str and c['expected'],'schema-negative-reason')
   names.append(c['name'])
  req(len(names)==len(set(names)),'schema-duplicate-case')
 return s
def validate(observed,raw_schema,external_sha):
 s=load_schema(raw_schema,external_sha)
 req(type(observed)is list and len(observed)==len(s['groups']),'ledger-group-count')
 for g,sg in zip(observed,s['groups']):
  req(type(g)is dict and set(g)=={'id','status','cases'},'ledger-group-fields')
  req(g['id']==sg['id'],'ledger-group-order')
  req(g['status']=='PASS','ledger-group-status')
  req(type(g['cases'])is list and len(g['cases'])==len(sg['cases']),'ledger-case-count')
  for c,e in zip(g['cases'],sg['cases']):
   req(type(c)is dict and set(c)==({'name','kind','status'} if e['kind']=='positive'else {'name','kind','status','expected','observed'}),'ledger-case-fields')
   req(c['name']==e['name'],'ledger-case-name')
   req(c['kind']==e['kind'],'ledger-case-kind')
   req(c['status']==('PASS' if e['kind']=='positive' else 'REJECTED'),'ledger-case-status')
   if e['kind']=='negative':
    req(type(c['expected'])is str and c['expected']==e['expected'],'ledger-expected-reason')
    req(type(c['observed'])is str and c['observed']==e['expected'],'ledger-observed-reason')
 return {'groups':len(observed),'cases':sum(len(g['cases'])for g in observed)}
