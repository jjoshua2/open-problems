"""Exact toy invocation; only reviewed consumer ingress and toy producer."""
import argparse,hashlib,json,sys
from pathlib import Path
from fractions import Fraction
import consumer as C
def wire(x):return json.dumps(x,sort_keys=True,separators=(',',':')).encode()
def run(case):
    if case.startswith('ast-'):
        src=Path(__file__).with_name('toy_producer.py').read_bytes()
        edits={'ast-ok':src,'ast-wrong-type':b'PAYLOAD="YWJj"','ast-duplicate':src+src,
               'ast-dynamic':b'PAYLOAD=bytes(4)','ast-nonascii':b'PAYLOAD=b"\\xff"','ast-missing':b'OTHER=b"YWJj"','ast-oversize':b'PAYLOAD=b"'+b'A'*129+b'"','ast-nested':src+b'def f():\n PAYLOAD=b"YWJj"\n','ast-alias':src+b'import foo as PAYLOAD\n'}
        assert C.payload(edits[case])==b'abc';return
    if case.startswith('row-'):
        rows={'row-ascii':'| toy | -1.25 t | -1.25 | comment |',
              'row-unicode':'| toy | −1.25 t | −1.25 | comment |',
              'row-unit':'| toy | -1.25 Ha | -1.25 | comment |',
              'row-prose':'| toy | -1.24 t | -1.24 | -1.25 |',
              'row-second':'| toy | -1.25 t | -1.24 | comment |',
              'row-confusable':'| toy | —1.25 t | -1.25 | comment |','row-id':'| other | -1.25 t | -1.25 | comment |','row-sign':'| toy | 1.25 t | 1.25 | comment |'}
        assert C.signed_row(rows[case],'toy',Fraction(-5,4))==Fraction(-5,4);return
    if case.startswith('rat-'):
        base={'integer':'17','scale':7,'schema':'toy-rational-v1','rounding':'exact'}
        rows={'rat-ok':wire(base),'rat-scale':wire(dict(base,scale=9)),
              'rat-bool':wire(dict(base,scale=True)),'rat-number':wire(dict(base,integer=17)),
              'rat-schema':wire(dict(base,schema='other')),'rat-rounding':wire(dict(base,rounding='floor')),
              'rat-duplicate':b'{"integer":"17","scale":7,"scale":7,"schema":"toy-rational-v1","rounding":"exact"}',
              'rat-overflow':b'{"integer":"17","scale":1e999,"schema":"toy-rational-v1","rounding":"exact"}'}
        assert C.scaled(rows[case],7)==Fraction(17,10**7);return
    if case.startswith('ns-'):
        static={'adapter.py':'toy-static-sha'};author=wire({'copy':static,'author_owned':{'PRELOCK':'author-prelock'}})
        digest=hashlib.sha256(author).hexdigest();authorization={'scope':'TOY_ONLY','PRELOCK':'independent-prelock'}
        auth=hashlib.sha256(wire(authorization)).hexdigest()
        term={'exit':0,'status':'complete','authorization_sha256':auth}
        run={'owner':'independent','authorization':authorization,'authorized':auth,'terminal':term,'terminal_sha256':hashlib.sha256(wire(term)).hexdigest(),'PRELOCK':'independent-prelock'}
        if case=='ns-author':digest='0'*64
        if case=='ns-copy':static={'adapter.py':'corrupt'}
        if case=='ns-missing-copy':static={}
        if case=='ns-owner':run['owner']='author'
        if case=='ns-auth':run['authorized']='changed-auth'
        if case=='ns-terminal':
            run['terminal']=dict(term,exit=1);run['terminal_sha256']=hashlib.sha256(wire(run['terminal'])).hexdigest()
        if case=='ns-terminal-digest':run['terminal_sha256']='0'*64
        if case=='ns-rehashed-auth':
            run['authorization']=dict(authorization,PRELOCK='changed-prelock');run['PRELOCK']='changed-prelock'
            run['authorized']=hashlib.sha256(wire(run['authorization'])).hexdigest()
            run['terminal']=dict(term,authorization_sha256=run['authorized'])
            run['terminal_sha256']=hashlib.sha256(wire(run['terminal'])).hexdigest()
        if case=='ns-crossed':
            run['PRELOCK']='author-prelock';run['authorization']=dict(authorization,PRELOCK='author-prelock')
            auth=hashlib.sha256(wire(run['authorization'])).hexdigest();run['authorized']=auth
            run['terminal']=dict(term,authorization_sha256=auth);run['terminal_sha256']=hashlib.sha256(wire(run['terminal'])).hexdigest()
        assert C.namespace(author,digest,static,wire(run),auth) is True;return
    raise RuntimeError('unknown case')
def main():
    p=argparse.ArgumentParser();p.add_argument('case');a=p.parse_args()
    try:run(a.case)
    except C.Reject as e:
        print(json.dumps({'case':a.case,'observed':'REJECT','reason':e.reason},sort_keys=True));return 23
    print(json.dumps({'case':a.case,'observed':'ADMIT','reason':'ok'},sort_keys=True));return 0
if __name__=='__main__':raise SystemExit(main())
