"""Namespace-separated offline manifest validation. No execution of copied files."""
from pathlib import Path, PurePosixPath
from dataclasses import dataclass
import hashlib, re, stat, os, unicodedata, json
HEX=re.compile(r'[0-9a-f]{64}\Z')
LINE=re.compile(r'([0-9a-f]{64})  (.+)\Z')
class ValidationError(ValueError): pass
def check(x,m):
    if not x:raise ValidationError(m)
def forbidden(c):
    # Reject C0/C1, formatting controls, line/paragraph and non-ASCII space
    # separators. Ordinary ASCII space in file names remains permitted.
    cat=unicodedata.category(c)
    return cat in ('Cc','Cf','Zl','Zp') or (cat=='Zs' and c!=' ')
def canonical_root(root):
    raw=os.fspath(root)
    check(isinstance(raw,str) and os.path.isabs(raw),'root must be absolute real path')
    check(os.path.normpath(raw)==raw and not any(forbidden(c) for c in raw),'noncanonical root')
    p=Path(raw)
    # Every ancestor from the filesystem anchor through the leaf must be real.
    cur=Path(p.anchor)
    for part in p.parts[1:]:
        cur=cur/part
        check(not cur.is_symlink(),'symlink ancestor in root')
        check(cur.exists() and stat.S_ISDIR(cur.lstat().st_mode),'non-directory root ancestor')
    check(p.is_dir() and p.resolve(strict=True)==p,'root not canonical real directory')
    return p
def safe_rel(name):
    check(isinstance(name,str) and bool(name),'empty path')
    if name.startswith('./'):name=name[2:]
    check(name and not name.startswith('/') and '\\' not in name and '\x00' not in name,'absolute/invalid path')
    parts=name.split('/')
    check(all(p not in ('','.','..') for p in parts),'noncanonical/traversing path')
    check(not any(forbidden(c) for c in name),'control/separator in path')
    return '/'.join(parts)
def safe_file(root,name):
    root=canonical_root(root)
    name=safe_rel(name)
    p=root
    for part in name.split('/'):
        p=p/part
        check(not p.is_symlink(),'symlink in namespace')
    check(p.is_file() and stat.S_ISREG(p.stat().st_mode),'missing/nonregular file '+name)
    check(root.resolve() in p.resolve().parents,'escape')
    return p
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()
def expected_digest(s):
    check(isinstance(s,str) and bool(HEX.fullmatch(s)),'invalid digest syntax')
    return s
def manifest(root,filename,expected):
    expected_digest(expected)
    f=safe_file(root,filename)
    check(sha(f)==expected,'manifest hash mismatch')
    rows={}
    # read_text/splitlines would translate CR or treat Unicode separators as
    # line ends. Parse the actual UTF-8 bytes and only literal LF.
    rawtext=f.read_bytes().decode('utf-8',errors='strict')
    check(rawtext.endswith('\n'),'manifest must end with LF')
    for raw in rawtext[:-1].split('\n'):
        check(not any(forbidden(c) for c in raw),'control/separator in manifest line')
        m=LINE.fullmatch(raw);check(m is not None,'manifest line grammar')
        h,name=m.groups();name=safe_rel(name)
        check(name not in rows,'duplicate manifest path '+name)
        check(name!=safe_rel(filename),'self reference')
        rows[name]=h
    check(bool(rows),'empty manifest')
    for name,h in rows.items():check(sha(safe_file(root,name))==h,'manifest entry mismatch '+name)
    return rows
def disjoint_roots(author,replay):
    a=canonical_root(author);r=canonical_root(replay)
    check(a!=r and a not in r.parents and r not in a.parents,'namespace roots overlap')
@dataclass(frozen=True)
class StaticCopy:
    author_rel:str
    replay_rel:str
    sha256:str
def policy_digest(author_manifest,prelock_manifest,static_required,run_owned,auth_name,auth_token,author_manifest_copy,run_schema):
    # The expected SHA must be pinned by an external reviewer; never derive the
    # expected value from an untrusted supplied runtime policy.
    obj={'author_manifest':author_manifest,'prelock_manifest':prelock_manifest,
         'static_required':[[x.author_rel,x.replay_rel,x.sha256]for x in static_required],
         'run_owned':list(run_owned),'auth_name':auth_name,'auth_token':auth_token,'author_manifest_copy':author_manifest_copy,'run_schema':run_schema}
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode('ascii')).hexdigest()
def terminal_policy_digest(prelock_manifest,terminal_manifest,required_terminal,prelaunch_policy_sha,terminal_type):
    obj={'prelock_manifest':prelock_manifest,'terminal_manifest':terminal_manifest,'required_terminal':list(required_terminal),'prelaunch_policy_sha':prelaunch_policy_sha,'terminal_type':terminal_type}
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode('ascii')).hexdigest()
def validate_prelaunch(author,replay,author_manifest,author_manifest_sha,prelock_manifest,prelock_sha,static_required,run_owned,auth_name,auth_token,author_manifest_copy,run_schema,policy_sha):
    """All author bytes checked in AUTHOR. Replay compares only a closed static map.

    Actual auth is required to equal the literal token and independent PRELOCK digest.
    Run-owned paths must be independent of copied-static paths, and are not enumerated
    by or compared to the author manifest. Actual PRELOCK excludes run-owned receipts.
    """
    disjoint_roots(author,replay)
    check(policy_digest(author_manifest,prelock_manifest,static_required,run_owned,auth_name,auth_token,author_manifest_copy,run_schema)==expected_digest(policy_sha),'reviewed prelaunch policy mismatch')
    ar=manifest(author,author_manifest,author_manifest_sha)
    pr=manifest(replay,prelock_manifest,prelock_sha)
    run=[safe_rel(x) for x in run_owned]
    check(len(run)==len(set(run)),'duplicate replay-owned path')
    run=set(run)
    validate_schema(run_schema,run,au=safe_rel(auth_name))
    ac=safe_rel(author_manifest_copy)
    check(ac not in run and ac!=safe_rel(prelock_manifest),'author manifest copy ownership')
    # Author FINAL manifest cannot contain itself. Its separately copied bytes
    # must match the external trusted anchor and own independent PRELOCK.
    check(pr.get(ac)==author_manifest_sha and sha(safe_file(replay,ac))==author_manifest_sha,'copied author FINAL anchor mismatch')
    au=safe_rel(auth_name)
    check(au in run,'authorization not replay-owned')
    check(safe_rel(prelock_manifest) not in run,'PRELOCK ownership collision')
    check(not run.intersection(pr),'post-PRELOCK path listed in PRELOCK')
    seen_source=set(); seen_dest=set()
    check(bool(static_required),'empty required static map')
    for item in static_required:
        s=safe_rel(item.author_rel);d=safe_rel(item.replay_rel);h=expected_digest(item.sha256)
        check(s not in seen_source and d not in seen_dest,'duplicate required copy map')
        check(d not in run and d not in (safe_rel(prelock_manifest),ac),'static/run ownership collision')
        seen_source.add(s);seen_dest.add(d)
        check(s in ar and ar[s]==h,'wrong authored static source '+s)
        check(d in pr and pr[d]==h,'missing/wrong independently PRELOCKed copy '+d)
        check(sha(safe_file(replay,d))==h,'corrupt required copy '+d)
    # Every independently frozen file is already verified by pr. New owned files
    # are checked locally only; never compare naming coincidence against AUTHOR.
    auth=safe_file(replay,au).read_bytes().decode('utf-8',errors='strict')
    check(auth==auth_token+'\nPRELOCK '+prelock_sha+'\n','replay authorization invalid')
    check(auth_token and '\n' not in auth_token,'authorization token grammar')
    return {'author_entries':len(ar),'replay_prelock_entries':len(pr),'required_static_copies':len(seen_dest),'owned_paths':len(run),'status':'PASS'}
def validate_schema(run_schema,run,au):
    check(isinstance(run_schema,dict) and bool(run_schema),'empty terminal schema')
    for terminal_type,spec in run_schema.items():
        check(isinstance(terminal_type,str) and terminal_type and isinstance(spec,dict),'empty/invalid terminal type schema')
        check(set(spec)=={'mode','required','auth','exit','result','cutoff'},'terminal schema fields')
        mode=spec['mode'];items=spec['required']
        check(mode in ('complete','invalid','cutoff') and isinstance(items,list) and items,'invalid/empty terminal type')
        paths=[safe_rel(x)for x in items]
        check(len(paths)==len(set(paths)) and set(paths)<=set(run),'terminal type not closed within prelaunch ownership')
        check(type(spec['auth']) is bool and spec['auth']==(au in paths),'authorization type schema mismatch')
        ex=spec['exit'];check(isinstance(ex,dict) and set(ex)=={'path','allowed'},'exit schema')
        ep=safe_rel(ex['path']);ev=ex['allowed']
        check(ep in paths and isinstance(ev,list) and ev and all(type(x)is int and 0<=x<=255 for x in ev) and len(set(ev))==len(ev),'exit code schema')
        if mode=='complete':
            check(spec['auth'] and ev==[0] and spec['cutoff'] is None,'completed run schema must require auth/zero exit/no cutoff')
            r=spec['result'];check(isinstance(r,dict) and set(r)=={'path','allowed_status'},'completed result schema')
            rp=safe_rel(r['path']);allowed=r['allowed_status']
            check(rp in paths and rp!=ep and rp!=au and isinstance(allowed,list) and allowed and len(set(allowed))==len(allowed) and all(x in ('PASS','NONWIN') for x in allowed),'result status schema')
        else:
            check(all(x!=0 for x in ev) and spec['result'] is None,'invalid/cutoff cannot have exit0 or completed result')
            if mode=='invalid':
                check(spec['cutoff'] is None,'invalid run cannot claim cutoff semantics')
            else:
                co=spec['cutoff'];check(isinstance(co,dict) and set(co)=={'path','deadline_epoch'},'cutoff schema')
                cp=safe_rel(co['path']);check(cp in paths and cp!=ep and cp!=au and type(co['deadline_epoch']) is int and co['deadline_epoch']>=0,'cutoff deadline schema')
def strict_json_file(p):
    def pairs(xs):
        out={}
        for k,v in xs:
            check(k not in out,'duplicate JSON field')
            out[k]=v
        return out
    try:
        return json.loads(p.read_bytes().decode('utf-8',errors='strict'),object_pairs_hook=pairs,parse_constant=lambda _:(check(False,'nonfinite JSON value')))
    except (ValueError,TypeError,UnicodeError) as e:raise ValidationError('invalid receipt JSON')from e
def read_exit(p):
    raw=p.read_bytes().decode('utf-8',errors='strict')
    check(re.fullmatch(r'(0|[1-9][0-9]*)\n',raw) is not None,'noncanonical exit receipt')
    code=int(raw[:-1]);check(0<=code<=255,'exit outside range')
    return code
def terminal_semantics(root,spec,auth_name,auth_token,prelock_sha):
    au=safe_rel(auth_name)
    if spec['auth']:
        auth=safe_file(root,au).read_bytes().decode('utf-8',errors='strict')
        check(auth==auth_token+'\nPRELOCK '+prelock_sha+'\n','terminal authorization invalid')
    code=read_exit(safe_file(root,spec['exit']['path']))
    check(code in spec['exit']['allowed'],'terminal exit code conflicts with reviewed type')
    if spec['result'] is not None:
        obj=strict_json_file(safe_file(root,spec['result']['path']))
        check(isinstance(obj,dict) and type(obj.get('status'))is str and obj['status'] in spec['result']['allowed_status'],'terminal result status conflicts with reviewed type')
    if spec['cutoff'] is not None:
        obj=strict_json_file(safe_file(root,spec['cutoff']['path']))
        check(isinstance(obj,dict) and set(obj)=={'observed_epoch','deadline_epoch'} and all(type(x)is int for x in obj.values()),'cutoff receipt fields')
        check(obj['deadline_epoch']==spec['cutoff']['deadline_epoch'] and obj['observed_epoch']>=obj['deadline_epoch'],'terminal cutoff not reached or wrong deadline')
def validate_terminal(replay,terminal_manifest,terminal_sha,prelock_manifest,prelock_sha,required_terminal,terminal_policy_sha,prelaunch_policy_sha,terminal_type,author_manifest,static_required,run_owned,auth_name,auth_token,author_manifest_copy,run_schema):
    """Post-run own receipt authentication, separate from AUTHOR entirely."""
    check(policy_digest(author_manifest,prelock_manifest,static_required,run_owned,auth_name,auth_token,author_manifest_copy,run_schema)==expected_digest(prelaunch_policy_sha),'reviewed prelaunch policy mismatch at terminal')
    run=[safe_rel(x)for x in run_owned];check(len(run)==len(set(run)),'duplicate prelaunch ownership')
    validate_schema(run_schema,set(run),au=safe_rel(auth_name))
    check(terminal_type in run_schema and bool(required_terminal) and list(required_terminal)==run_schema[terminal_type]['required'],'terminal receipts differ from reviewed type schema')
    check(terminal_policy_digest(prelock_manifest,terminal_manifest,required_terminal,prelaunch_policy_sha,terminal_type)==expected_digest(terminal_policy_sha),'reviewed terminal policy mismatch')
    pr=manifest(replay,prelock_manifest,prelock_sha)
    tr=manifest(replay,terminal_manifest,terminal_sha)
    check(all(tr.get(k)==h for k,h in pr.items()),'terminal changed prior PRELOCK entry')
    check(tr.get(safe_rel(prelock_manifest))==prelock_sha,'terminal missing prior PRELOCK')
    names=[safe_rel(x) for x in required_terminal]
    check(len(names)==len(set(names)),'duplicate terminal required path')
    check(all(n in tr and n not in pr for n in names),'missing/overlapping own terminal receipt')
    check(set(tr).intersection(run)==set(names),'unexpected or omitted run-owned manifest receipt')
    # New run-owned artifacts must not be silently omitted under another terminal type.
    root=canonical_root(replay)
    for n in run:
        candidate=root/n
        present=candidate.exists() or candidate.is_symlink()
        check(present==(n in names),'actual run-owned path differs from reviewed terminal type '+n)
        if present:safe_file(root,n)
    terminal_semantics(root,run_schema[terminal_type],auth_name,auth_token,prelock_sha)
    return {'terminal_entries':len(tr),'prior_entries':len(pr),'required_receipts':len(names),'status':'PASS'}
