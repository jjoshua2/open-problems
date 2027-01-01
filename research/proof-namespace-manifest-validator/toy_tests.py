"""Unrelated tiny ASCII file fixtures only; never access actual proof paths or NPZ."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
from validator import *
def put(root,name,text):
    p=root/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(text)
def make_manifest(root,name,files):
    p=root/name;p.write_text(''.join(f'{sha(root/f)}  ./{f}\n'for f in files));return sha(p)
passed=[]
def ok(name,fn):
    r=fn();passed.append((name,'PASS'));return r
def reject(name,fn):
    try:fn()
    except (ValidationError,UnicodeError,FileNotFoundError):passed.append((name,'REJECTED'))
    else:raise AssertionError(name+' accepted')
with TemporaryDirectory(prefix='namespace-toy-') as t:
    base=Path(t);a=base/'AUTHOR';r=base/'REPLAY';a.mkdir();r.mkdir()
    auth_token='APPROVED-TOY-ONLY'
    static={'code/module.txt':'static module bytes\n','data/input.txt':'data literal\n'}
    for k,v in static.items():put(a,k,v);put(r,k,v)
    for k,v in {'PRELOCK.sha256':'author prelock text\n','launch.sh':'author launcher text\n','RUN.stderr':'author stderr\n','RUN.exit':'author exit\n','REVIEW-AUTHORIZATION.txt':'author authorization\n'}.items():put(a,k,v)
    authorfiles=list(static)+['PRELOCK.sha256','launch.sh','RUN.stderr','RUN.exit','REVIEW-AUTHORIZATION.txt']
    ah=make_manifest(a,'FINAL-AUTHOR.sha256',authorfiles)
    put(r,'AUTHOR-FINAL.sha256',(a/'FINAL-AUTHOR.sha256').read_text())
    put(r,'launch.sh','different independent launcher text\n')
    put(r,'controls.txt','independent controls\n')
    ph=make_manifest(r,'PRELOCK.sha256',list(static)+['AUTHOR-FINAL.sha256','launch.sh','controls.txt'])
    copies=[StaticCopy(k,k,sha(a/k))for k in static]
    complete=['REVIEW-AUTHORIZATION.txt','RUN.stderr','RUN.stdout','RUN.exit','RUN.start','RUN.end','RESULT.json']
    invalid=complete[:-1]
    cutoff=['RUN.exit','CUTOFF.json']
    owned=complete+['CUTOFF.json']
    schema={'complete':{'mode':'complete','required':complete,'auth':True,'exit':{'path':'RUN.exit','allowed':[0]},'result':{'path':'RESULT.json','allowed_status':['PASS','NONWIN']},'cutoff':None},
            'invalid':{'mode':'invalid','required':invalid,'auth':True,'exit':{'path':'RUN.exit','allowed':[1]},'result':None,'cutoff':None},
            'cutoff':{'mode':'cutoff','required':cutoff,'auth':False,'exit':{'path':'RUN.exit','allowed':[125]},'result':None,'cutoff':{'path':'CUTOFF.json','deadline_epoch':100}}}
    manifest_copy='AUTHOR-FINAL.sha256'
    policy=policy_digest('FINAL-AUTHOR.sha256','PRELOCK.sha256',copies,owned,'REVIEW-AUTHORIZATION.txt',auth_token,manifest_copy,schema)
    def validate(am=ah,pm=ph,cp=copies,auth=auth_token,policy_sha=policy,aroot=a,rroot=r,own=owned):
        return validate_prelaunch(aroot,rroot,'FINAL-AUTHOR.sha256',am,'PRELOCK.sha256',pm,cp,own,'REVIEW-AUTHORIZATION.txt',auth,manifest_copy,schema,policy_sha)
    def fixture_policy(cp=copies,auth=auth_token,own=owned):
        # Synthetic externally pinned policy for deliberate parser-negative fixtures.
        return policy_digest('FINAL-AUTHOR.sha256','PRELOCK.sha256',cp,own,'REVIEW-AUTHORIZATION.txt',auth,manifest_copy,schema)
    # Critical stage: own authorization and runtime logs exist before second source validation.
    put(r,'REVIEW-AUTHORIZATION.txt',auth_token+'\nPRELOCK '+ph+'\n')
    put(r,'RUN.stderr','independent stderr not author\n');put(r,'RUN.stdout','independent stdout\n');put(r,'RUN.start','toy clock\n')
    baseline=ok('positive after authorization and runtime same-named receipts',validate)
    assert sha(r/'PRELOCK.sha256')!=sha(a/'PRELOCK.sha256') and sha(r/'RUN.stderr')!=sha(a/'RUN.stderr')
    # Exact author validation catches corruption even on non-copied run-specific files.
    memo=(a/'RUN.exit').read_text();put(a,'RUN.exit','mutated author\n')
    reject('altered noncopied author runtime receipt',validate);put(a,'RUN.exit',memo)
    memo=(a/'code/module.txt').read_text();put(a,'code/module.txt','mutated author module\n')
    reject('altered author copied module',validate);put(a,'code/module.txt',memo)
    # The author FINAL itself has separate trusted anchor, not manifest self-reference.
    p=r/manifest_copy;memo=p.read_text();p.unlink();reject('copied author FINAL missing',validate);p.write_text(memo)
    p.write_text('corrupt manifest copy');reject('copied author FINAL corrupt',validate);p.write_text(memo)
    # Replay static file absent/corrupt must reject, even if not present in directory scan.
    p=r/'code/module.txt';memo=p.read_text();p.unlink();reject('required static module missing',validate);p.write_text(memo)
    p.write_text('corrupted replay module\n');reject('required static module corrupt',validate);p.write_text(memo)
    bad=list(copies)+[StaticCopy('code/module.txt','data/dup.txt',sha(a/'code/module.txt'))]
    reject('duplicate required source',lambda:validate(cp=bad,policy_sha=fixture_policy(cp=bad)))
    bad=[copies[0],StaticCopy('data/input.txt','code/module.txt',sha(a/'data/input.txt'))]
    reject('duplicate required destination',lambda:validate(cp=bad,policy_sha=fixture_policy(cp=bad)))
    bad=[StaticCopy('RUN.stderr','RUN.stderr',sha(a/'RUN.stderr'))]
    reject('run-owned name accidentally included as static copy',lambda:validate(cp=bad,policy_sha=fixture_policy(cp=bad)))
    bad=[StaticCopy('code/module.txt','code/module.txt','0'*64)]
    reject('incorrect closed-map digest',lambda:validate(cp=bad,policy_sha=fixture_policy(cp=bad)))
    reject('wrong trusted author manifest digest',lambda:validate(am='0'*64))
    reject('wrong independently frozen PRELOCK digest',lambda:validate(pm='0'*64))
    reject('wrong independent auth token',lambda:validate(auth='APPROVED-WRONG',policy_sha=fixture_policy(auth='APPROVED-WRONG')))
    memo=(r/'REVIEW-AUTHORIZATION.txt').read_text();put(r,'REVIEW-AUTHORIZATION.txt',auth_token+'\nPRELOCK '+ah+'\n')
    reject('wrong auth PRELOCK binding',validate);put(r,'REVIEW-AUTHORIZATION.txt',memo)
    # Manifest parser negative controls with intentionally matching malicious manifest digest.
    mf=a/'FINAL-AUTHOR.sha256';original=mf.read_text()
    for name,line in [('path traversal','0'*64+'  ../outside\n'),('absolute path','0'*64+'  /outside\n'),('duplicate canonical alias',sha(a/'code/module.txt')+'  code/module.txt\n'),('missing authored file','0'*64+'  ./missing.txt\n')]:
        mf.write_text(original+line);reject(name,lambda:validate(am=sha(mf)))
    mf.write_text(original)
    # Literal LF UTF-8, no universal-newline translation or splitlines acceptance.
    for label,sep in [('bare CR','\r'),('CRLF','\r\n'),('VT','\v'),('formfeed','\f'),('NEL','\u0085'),('Unicode line separator','\u2028'),('Unicode paragraph separator','\u2029'),('FS control','\x1c'),('bidi control','\u202e'),('NBSP separator','\u00a0')]:
        data=original.replace('\n',sep,1).encode('utf-8')
        mf.write_bytes(data);reject('manifest rejects '+label,lambda:validate(am=sha(mf)))
    mf.write_bytes(original.encode()+b'\xff\n');reject('invalid UTF-8',lambda:validate(am=sha(mf)))
    mf.write_bytes(original.rstrip('\n').encode());reject('missing final LF',lambda:validate(am=sha(mf)))
    mf.write_text(original)
    # Canonical real roots, no symlink in ancestor chain.
    nested=base/'real-parent';nested.mkdir()
    alias=base/'alias-parent';alias.symlink_to(nested,target_is_directory=True)
    nested_author=nested/'AUTH';nested_author.mkdir()
    reject('symlink root ancestor',lambda:validate(aroot=alias/'AUTH'))
    reject('root leaf symlink',lambda:validate(aroot=alias))
    reject('root path dotdot noncanonical',lambda:validate(aroot=str(base/'real-parent')+'/../AUTHOR'))
    reject('relative root',lambda:validate(aroot='AUTHOR'))
    # A runtime policy change cannot silently alter the externally pinned map.
    reject('closed map changed after review',lambda:validate(cp=copies[:1]))
    reject('run-owned list changed after review',lambda:validate(own=owned+['EXTRA.log']))
    reject('wrong reviewed prelaunch policy digest',lambda:validate(policy_sha='0'*64))
    # Even a symlink pointing inside a namespace is rejected.
    p=a/'code/module.txt';sav=p.read_text();p.unlink();p.symlink_to(a/'data/input.txt');reject('author symlink',validate);p.unlink();p.write_text(sav)
    ok('positive restored namespaces',validate)
    # Independent own terminal is separately authenticated; compare required receipts only to own terminal.
    for k,v in {'RUN.exit':'0\n','RUN.end':'toy end\n','RESULT.json':'{"status":"PASS"}\n'}.items():put(r,k,v)
    tm=make_manifest(r,'FINAL-REPLAY.sha256',list(static)+['AUTHOR-FINAL.sha256','launch.sh','controls.txt','PRELOCK.sha256']+complete)
    def tp_digest(name='FINAL-REPLAY.sha256',items=complete,kind='complete'):
        return terminal_policy_digest('PRELOCK.sha256',name,items,policy,kind)
    tp=tp_digest()
    def endcheck(name='FINAL-REPLAY.sha256',tm=tm,items=complete,kind='complete',tpolicy=tp,ppolicy=policy):
        return validate_terminal(r,name,tm,'PRELOCK.sha256',ph,items,tpolicy,ppolicy,kind,'FINAL-AUTHOR.sha256',copies,owned,'REVIEW-AUTHORIZATION.txt',auth_token,manifest_copy,schema)
    end=ok('positive independent terminal receipts',endcheck)
    reject('terminal list changed after review',lambda:endcheck(items=invalid))
    reject('wrong reviewed terminal policy digest',lambda:endcheck(tpolicy='0'*64))
    memo=(r/'RUN.exit').read_text();put(r,'RUN.exit','1\n')
    reject('corrupt independent terminal runtime receipt',endcheck);put(r,'RUN.exit',memo)
    reject('wrong own terminal digest',lambda:endcheck(tm='0'*64))
    tm2=make_manifest(r,'MISSING-RECEIPT.sha256',list(static)+['AUTHOR-FINAL.sha256','launch.sh','controls.txt','PRELOCK.sha256']+[k for k in complete if k!='RUN.end'])
    reject('missing required terminal receipt from manifest',lambda:endcheck(name='MISSING-RECEIPT.sha256',tm=tm2,tpolicy=tp_digest(name='MISSING-RECEIPT.sha256')))
    reject('empty terminal required list',lambda:endcheck(items=[],tpolicy=tp_digest(items=[])))
    reject('wrong linked prelaunch policy',lambda:endcheck(ppolicy='0'*64))
    reject('terminal type not reviewed',lambda:endcheck(kind='unknown',tpolicy=tp_digest(kind='unknown')))
    # Explicit alternate invalid terminal list (result never made) bound to same
    # prelaunch schema and its own manifest/digest, not arbitrary shorter list.
    badtm=make_manifest(r,'INVALID-REPLAY.sha256',list(static)+['AUTHOR-FINAL.sha256','launch.sh','controls.txt','PRELOCK.sha256']+invalid)
    invalid_check=lambda:endcheck(name='INVALID-REPLAY.sha256',tm=badtm,items=invalid,kind='invalid',tpolicy=tp_digest(name='INVALID-REPLAY.sha256',items=invalid,kind='invalid'))
    reject('invalid terminal cannot silently omit existing result',invalid_check)
    # Rehashed terminal with mutated auth is rejected even though own hash matches.
    ap=r/'REVIEW-AUTHORIZATION.txt';auth_original=ap.read_bytes()
    ap.write_bytes(b'MUTATED-TOY\nPRELOCK '+ph.encode()+b'\n')
    files=list(static)+['AUTHOR-FINAL.sha256','launch.sh','controls.txt','PRELOCK.sha256']+complete
    x=make_manifest(r,'MUTATED-AUTH.sha256',files)
    reject('rehashed terminal mutated auth token',lambda:endcheck(name='MUTATED-AUTH.sha256',tm=x,tpolicy=tp_digest(name='MUTATED-AUTH.sha256')))
    ap.write_bytes((auth_token+'\nPRELOCK '+ah+'\n').encode());x=make_manifest(r,'MUTATED-AUTH.sha256',files)
    reject('rehashed terminal wrong auth PRELOCK',lambda:endcheck(name='MUTATED-AUTH.sha256',tm=x,tpolicy=tp_digest(name='MUTATED-AUTH.sha256')))
    ap.write_bytes(auth_original)
    # Completed result status and exit must satisfy anchored type even when rehashed.
    ep=r/'RUN.exit';ep.write_text('1\n');x=make_manifest(r,'BAD-COMPLETE.sha256',files)
    reject('rehashed completed terminal nonzero exit',lambda:endcheck(name='BAD-COMPLETE.sha256',tm=x,tpolicy=tp_digest(name='BAD-COMPLETE.sha256')))
    ep.write_text('0\n')
    rp=r/'RESULT.json';raw=rp.read_text()
    for label,value in [('wrong result status','{"status":"INVALID"}'),('duplicate result status','{"status":"PASS","status":"NONWIN"}'),('wrong result type','{"status":0}')]:
        rp.write_text(value+'\n');x=make_manifest(r,'BAD-COMPLETE.sha256',files)
        reject('rehashed '+label,lambda:endcheck(name='BAD-COMPLETE.sha256',tm=x,tpolicy=tp_digest(name='BAD-COMPLETE.sha256')))
    rp.write_text(raw)
    # Invalid outcome modeled separately: no completed result, and nonzero exit.
    rp.unlink()
    badtm=make_manifest(r,'INVALID-REPLAY.sha256',list(static)+['AUTHOR-FINAL.sha256','launch.sh','controls.txt','PRELOCK.sha256']+invalid)
    reject('rehashed invalid terminal exit0',invalid_check)
    ep.write_text('1\n')
    badtm=make_manifest(r,'INVALID-REPLAY.sha256',list(static)+['AUTHOR-FINAL.sha256','launch.sh','controls.txt','PRELOCK.sha256']+invalid)
    ok('positive invalid type nonzero exit and no result',invalid_check)
    ep.write_text('0\n');rp.write_text(raw)
    ok('positive final source check after all run receipts',validate)
    # Pretarget cutoff toy: exact reviewed cutoff type, no auth, start, logs/results.
    saved={name:(r/name).read_bytes()for name in complete}
    for name in complete:(r/name).unlink()
    put(r,'RUN.exit','125\n');put(r,'CUTOFF.json','{"observed_epoch":101,"deadline_epoch":100}\n')
    cfiles=list(static)+['AUTHOR-FINAL.sha256','launch.sh','controls.txt','PRELOCK.sha256']+cutoff
    ctm=make_manifest(r,'CUTOFF-REPLAY.sha256',cfiles)
    ccheck=lambda:endcheck(name='CUTOFF-REPLAY.sha256',tm=ctm,items=cutoff,kind='cutoff',tpolicy=tp_digest(name='CUTOFF-REPLAY.sha256',items=cutoff,kind='cutoff'))
    ok('positive reviewed cutoff after deadline exit125',ccheck)
    put(r,'CUTOFF.json','{"observed_epoch":99,"deadline_epoch":100}\n');ctm=make_manifest(r,'CUTOFF-REPLAY.sha256',cfiles)
    reject('rehashed cutoff before deadline',ccheck)
    put(r,'CUTOFF.json','{"observed_epoch":101,"deadline_epoch":99}\n');ctm=make_manifest(r,'CUTOFF-REPLAY.sha256',cfiles)
    reject('rehashed cutoff wrong anchored deadline',ccheck)
    put(r,'CUTOFF.json','{"observed_epoch":101,"deadline_epoch":100}\n');put(r,'RUN.exit','0\n');ctm=make_manifest(r,'CUTOFF-REPLAY.sha256',cfiles)
    reject('rehashed cutoff exit0',ccheck)
    # No completed result can exist for cutoff type.
    put(r,'RUN.exit','125\n');put(r,'RESULT.json','{"status":"PASS"}\n')
    ctm=make_manifest(r,'CUTOFF-REPLAY.sha256',cfiles)
    reject('cutoff may not omit existing result',ccheck)
    (r/'RESULT.json').unlink();(r/'CUTOFF.json').unlink();(r/'RUN.exit').unlink()
    for name,data in saved.items():(r/name).write_bytes(data)
    assert len(passed)==64,len(passed)
    print(json.dumps({'scope':'unrelated ASCII file harness only; no proof or witness access','baseline':baseline,'terminal':end,'checks':passed,'status':'PASS'},indent=2))
