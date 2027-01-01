"""Unrelated tests for preflight metadata/observations; pass toy root via argv."""
import importlib.util,hashlib,json,os,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(sys.argv.pop(1)).resolve()
spec=importlib.util.spec_from_file_location('native_contract_preflight',ROOT/'preflight.py')
H=importlib.util.module_from_spec(spec);spec.loader.exec_module(H)
CONTRACT='7031b086582305186e1c22c057d0be07363c005b2b089a6b77af45cee85fd016'
ROLES='18dbe8077a44c36aeb069c1160f5f8c290861bde5dbe61471a69a59678189aa8'
def raw(x):return (json.dumps(x,sort_keys=True)+'\n').encode()
class Tests(unittest.TestCase):
    def test_static_contract(self):
        root,c,files,n=H.metadata(ROOT,CONTRACT,ROLES)
        self.assertEqual(root,ROOT);self.assertEqual(len(c['expected_cases']),35);self.assertEqual(len(files),4)
    def test_wrong_contract_pin(self):
        with self.assertRaisesRegex(H.Hold,'file digest'):H.metadata(ROOT,'0'*64,ROLES)
    def test_wrong_roles_pin(self):
        with self.assertRaisesRegex(H.Hold,'file digest'):H.metadata(ROOT,CONTRACT,'0'*64)
    def test_noncanonical(self):
        for s in ('/etc/passwd','../a','a//b','a/./b','a\\b','a\r',''):
            with self.subTest(s=s),self.assertRaises(H.Hold):H.rel(s)
    def test_duplicate_json(self):
        with self.assertRaisesRegex(H.Hold,'duplicate'):H.strict(b'{"a":1,"a":2}')
    def test_nonfinite_json(self):
        with self.assertRaises(H.Hold):H.strict(b'{"a":NaN}')
    def test_float_overflow(self):
        for x in (b'{"a":1e999}',b'{"a":1.0}',b'{"a":-Infinity}'):
            with self.subTest(x=x),self.assertRaises(H.Hold):H.strict(x)
    def test_role_mutations(self):
        r=json.loads((ROOT/'roles.json').read_bytes());H.role_mapping(r)
        for field,value in [('role','producer'),('path','outside/consumer.py'),('path','./consumer.py'),('sha256','bad')]:
            x=json.loads(json.dumps(r));x['files'][1][field]=value
            with self.subTest(field=field,value=value),self.assertRaises(H.Hold):H.role_mapping(x)
        x=json.loads(json.dumps(r));x['files'].pop()
        with self.assertRaises(H.Hold):H.role_mapping(x)
    def test_receipt_inventory_and_order(self):
        names={'a.native.json','a.stdout','a.stderr','TERMINAL.json'};inv=names|{'NATIVE-FINAL.sha256'}
        lines=[('0'*64+'  '+n+'\n').encode() for n in sorted(names)]
        H.receipt_index(b''.join(lines),names,inv)
        for bad in [lines[:-1],lines[::-1],lines+[lines[0]]]:
            with self.assertRaises(H.Hold):H.receipt_index(b''.join(bad),names,inv)
        with self.assertRaises(H.Hold):H.receipt_index(b''.join(lines),names,inv-{'a.stdout'})
        x=[{'case':'a'},{'case':'b'}];H.complete_observations(x,x)
        for bad in [x[:-1],x[::-1],x+[x[0]]]:
            with self.assertRaises(H.Hold):H.complete_observations(bad,x)
    def test_bounded_reader(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);(p/'a').write_bytes(b'toy');r=H.Reader(p)
            self.assertEqual(r.read('a',8,H.sha(b'toy')),b'toy')
            with self.assertRaisesRegex(H.Hold,'duplicate'):r.read('a',8,H.sha(b'toy'))
            with self.assertRaisesRegex(H.Hold,'cap'):H.Reader(p).read('a',1,H.sha(b'toy'))
            with self.assertRaisesRegex(H.Hold,'digest'):H.Reader(p).read('a',8,'0'*64)
            (p/'link').symlink_to(p/'a')
            with self.assertRaisesRegex(H.Hold,'symlink'):H.Reader(p).read('link',8,H.sha(b'toy'))
            (p/'dir').mkdir();(p/'dirlink').symlink_to(p/'dir',target_is_directory=True)
            with self.assertRaisesRegex(H.Hold,'symlink'):H.Reader(p/'dirlink')
    def test_observation_positive_and_negative(self):
        w={'id':'toy','expected':'REJECT','reason':'bad-format'}
        good={'case':'toy','observed':'REJECT','reason':'bad-format'}
        self.assertEqual(H.observation(23,raw(good),b'',w),good)
        admit={'id':'toy','expected':'ADMIT','reason':'ok'}
        a={'case':'toy','observed':'ADMIT','reason':'ok'}
        self.assertEqual(H.observation(0,raw(a),b'',admit),a)
    def test_wrong_reason_crash_and_spoof(self):
        w={'id':'toy','expected':'REJECT','reason':'bad-format'}
        good={'case':'toy','observed':'REJECT','reason':'bad-format'}
        bad=[(23,raw(dict(good,reason='wrong')),b''),(-9,raw(good),b''),
             (0,raw(good),b''),(23,raw(dict(good,observed='ADMIT')),b''),
             (23,raw(good)+raw(good),b''),(23,raw(good),b'err'),
             (23,raw(dict(good,case='other')),b''),(23,raw(dict(good,reason=1)),b''),
             (23,b'{"case":"toy","observed":"REJECT","reason":"bad-format","reason":"bad-format"}\n',b'')]
        for rc,out,err in bad:
            with self.subTest(rc=rc,out=out),self.assertRaises(H.Hold):H.observation(rc,out,err,w)
if __name__=='__main__':unittest.main()
