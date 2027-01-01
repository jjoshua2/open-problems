"""Unrelated import-safe toy production ingress. No import-time I/O."""
import ast,base64,hashlib,json,re
from fractions import Fraction
class Reject(ValueError):
    def __init__(self,reason):super().__init__(reason);self.reason=reason
def need(ok,reason):
    if not ok:raise Reject(reason)
def strict(raw):
    def pairs(items):
        d={}
        for k,v in items:need(k not in d,'duplicate-json');d[k]=v
        return d
    try:return json.loads(raw,object_pairs_hook=pairs,parse_constant=lambda _: (_ for _ in ()).throw(Reject('nonfinite-json')),parse_float=lambda _:(_ for _ in ()).throw(Reject('float-json')))
    except (UnicodeError,json.JSONDecodeError) as ex:raise Reject('json-syntax') from ex
def payload(raw):
    need(type(raw) is bytes and 0<len(raw)<=2048,'source-cap')
    try:t=ast.parse(raw)
    except SyntaxError as ex:raise Reject('source-syntax') from ex
    xs=[x for x in t.body if isinstance(x,ast.Assign) and len(x.targets)==1 and isinstance(x.targets[0],ast.Name) and x.targets[0].id=='PAYLOAD']
    need(len(xs)==1,'binding')
    need(isinstance(xs[0].value,ast.Constant) and type(xs[0].value.value) is bytes,'literal-type')
    permitted=xs[0].targets[0]
    for n in ast.walk(t):
        if isinstance(n,ast.Name) and n.id=='PAYLOAD' and not isinstance(n.ctx,ast.Load):need(n is permitted,'other-binding')
        if isinstance(n,ast.alias):need(n.asname!='PAYLOAD' and n.name.split('.')[0]!='PAYLOAD','other-binding')
        if isinstance(n,ast.arg):need(n.arg!='PAYLOAD','other-binding')
        if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef,ast.ExceptHandler,ast.MatchAs,ast.MatchStar)):need(n.name!='PAYLOAD','other-binding')
        if isinstance(n,ast.MatchMapping):need(n.rest!='PAYLOAD','other-binding')
        if isinstance(n,(ast.Global,ast.Nonlocal)):need('PAYLOAD' not in n.names,'other-binding')
        if isinstance(n,ast.Attribute) and n.attr=='PAYLOAD' and not isinstance(n.ctx,ast.Load):raise Reject('other-binding')
        if type(n).__name__ in ('TypeVar','ParamSpec','TypeVarTuple'):need(n.name!='PAYLOAD','other-binding')
    b=xs[0].value.value;need(0<len(b)<=128,'encoded-cap')
    try:s=b.decode('ascii');return base64.b64decode(s,validate=True)
    except (UnicodeError,ValueError) as ex:raise Reject('ascii-or-base64') from ex
DEC=re.compile(r'[-−]?(?:0|[1-9][0-9]*)\.[0-9]+',re.ASCII)
def decimal(s):
    need(type(s) is str and DEC.fullmatch(s) is not None,'number-syntax')
    return Fraction('-'+s[1:] if s.startswith('−') else s)
def signed_row(raw,identifier,reference):
    need(type(raw) is str,'row-type')
    x=raw.split('|');need(len(x)==6 and x[0]==x[-1]=='','row-columns')
    id_,shown,exact=(v.strip(' ') for v in x[1:4]);need(id_==identifier,'row-id')
    u=shown.split(' ',1);need(len(u)==2 and u[1]=='t','row-unit')
    need(decimal(u[0])==decimal(exact)==reference,'row-value')
    return reference
def scaled(raw,expected):
    x=strict(raw);need(type(x) is dict and set(x)=={'integer','scale','schema','rounding'},'rational-fields')
    need(x['schema']=='toy-rational-v1','rational-schema')
    need(x['rounding']=='exact','rational-rounding')
    need(type(x['scale']) is int and x['scale']==expected,'rational-scale')
    need(type(x['integer']) is str and re.fullmatch(r'-?(?:0|[1-9][0-9]*)',x['integer']) is not None,'rational-integer')
    return Fraction(int(x['integer']),10**expected)
def namespace(author_raw,author_anchor,copy_map,run_raw,auth_anchor):
    need(hashlib.sha256(author_raw).hexdigest()==author_anchor,'author-anchor')
    a=strict(author_raw);r=strict(run_raw)
    need(type(a) is dict and set(a)=={'copy','author_owned'},'author-schema')
    need(type(a['copy']) is dict and type(a['author_owned']) is dict and a['copy']==copy_map,'copy-map')
    need(type(r) is dict and set(r)=={'owner','authorization','authorized','terminal','terminal_sha256','PRELOCK'},'run-schema')
    need(r['owner']=='independent','run-owner')
    def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
    need(type(r['authorization']) is dict and set(r['authorization'])=={'scope','PRELOCK'} and r['authorization']['scope']=='TOY_ONLY' and r['authorization']['PRELOCK']==r['PRELOCK'],'authorization-schema')
    need(type(r['authorized']) is str and r['authorized']==auth_anchor==digest(r['authorization']),'auth-anchor')
    need(type(r['terminal']) is dict and set(r['terminal'])=={'exit','status','authorization_sha256'},'terminal-schema')
    need(type(r['terminal_sha256']) is str and r['terminal_sha256']==digest(r['terminal']) and r['terminal']['authorization_sha256']==auth_anchor,'terminal-anchor')
    need(type(r['terminal']['exit']) is int and r['terminal']['exit']==0 and r['terminal']['status']=='complete','terminal-state')
    need(type(r['PRELOCK']) is str and r['PRELOCK']!=a['author_owned'].get('PRELOCK'),'namespace-separation')
    return True
