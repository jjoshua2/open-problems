"""Download only checksummed public sources and weights from the two immutable entries."""
from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
BASE='https://raw.githubusercontent.com/jjoshua2/open-problems'
ROOT=Path(__file__).resolve().parent
ENTRIES={
16: ('1a5ebc0d3ff9a1f08aafe648dc9be122e74bf2a9','6x16-shift-sum',{
    'state.npz':'b10fff98129e544b7369706d7708abe42badaa8836b0b65b3f128d88a82cd04f',
    'fast_host.cpp':'24da27f43167dabb6ed3a18843a139db18d18f327cf18fcc4286c806530b20d5',
    'host_state.py':'21526834e364941e174d357ed6c8a732949d382eebb0ead8466b93140c5b0ec9'}),
32: ('b8db95040017c7b4c5ddfde45191818cd5e0a240','6x32',{
    'state.npz':'884d7033dbfe84c807f7465ef36f1ad617b793c7024495cff5750ffa1911126a',
    'fast_host.cpp':'069a5398e4cc5cd1ad4977c1c6c9ddd1bc3a8f532b424c376d9e8979ea148ac0',
    'host_state.py':'4b8e894ede8d89b9e62efc4733cc703a7abca0691428bfe5aa62d451ad363872'})}

def fetch():
    for ly,(ref,name,files) in ENTRIES.items():
        for filename,expected in files.items():
            path=ROOT/str(ly)/filename
            path.parent.mkdir(exist_ok=True)
            if path.exists():
                content=path.read_bytes()
            else:
                url=f'{BASE}/{ref}/research/hubbard-response/entry/{name}/{filename}'
                with urlopen(url,timeout=60) as src:
                    content=src.read()
            if sha256(content).hexdigest()!=expected:
                raise ValueError(f'wrong SHA256 for {path}')
            if not path.exists():
                with path.open('xb') as f: f.write(content)
            print(path.relative_to(ROOT),'OK')
if __name__=='__main__': fetch()
