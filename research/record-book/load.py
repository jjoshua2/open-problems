import json, math, collections
Q='data/qmbl.json'
def load():
    q=json.load(open(Q))
    return q['instances']
def rows(i, unflagged=True):
    for r in i['rows']:
        if unflagged and r.get('defect'): continue
        yield r
def best(i, bt):
    c=[r for r in rows(i) if r['bound_type']==bt]
    if not c: return None
    return min(c,key=lambda r:r['energy'])
def bestup(i):
    """lowest rigorous upper bound: variational, projected (fixed node, not CP) or exact"""
    c=[r for r in rows(i) if r['bound_type'] in('variational','exact') or (r['bound_type']=='projected' and not r['method'].startswith(('CP','ph')))]
    if not c: return None
    return min(c,key=lambda r:r['energy'])
