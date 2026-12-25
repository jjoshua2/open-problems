from pathlib import Path
import base64,zlib,hashlib,json
here=Path(__file__).resolve().parent
armor=''.join((here/f'complete-result-{i}.b64').read_text() for i in range(1,5))
assert len(armor)==23356
assert hashlib.sha256(armor.encode()).hexdigest()=='5ccef61c07683a2393338752f92ce76c2bc37020fce0aa737bd015d5c6520fb7'
raw=zlib.decompress(base64.b64decode(armor))
assert len(raw)==84988 and hashlib.sha256(raw).hexdigest()=='02a329d2d12851f45f39c19550c115e7046b4e94af968679d098998207645100'
d=json.loads(raw)
assert len(d['rows'])==28 and len(d['means'])==616
print(raw.decode())
