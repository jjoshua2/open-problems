"""Compare with previously archived numerical references only after certification."""
import csv
from fractions import Fraction as Q
from pathlib import Path
import io, json, tarfile
here = Path(__file__).resolve().parent
spin = here.parent / "certified-Spin114-fixed-product-dimer-uppers"
data = b"".join(p.read_bytes() for p in sorted(spin.glob("proof.tar.gz.part-*")))
with tarfile.open(fileobj=io.BytesIO(data)) as arc:
    for r in list(csv.DictReader((here / 'chains/bounds.csv').open()))[1:]:
        key = r["instance"]
        name = "Spin114-600-pinclosure-actual-20270101/A/inputs/official-main/" + key + ".json"
        x = json.load(arc.extractfile(name), parse_float=Q)
        assert x["instance_id"] == key
        exact, = [t["energy"] for t in x["rows"] if t["bound_type"] == "exact"]
        gap = Q(r['raw_upper']) - exact
        if x["n_sites"] < 200:
            assert abs(gap) < Q(1, 10**9)
        else:
            assert gap > 0
        print(key, "existing exact tag, U minus display", float(gap))
tfi = here.parent / "certified-TFI18-open-fixed-product-uppers"
with tarfile.open(tfi / 'evidence.tar.gz') as arc:
    for r in csv.DictReader((here.parent / 'ising-rotations/results.csv').open()):
        key = r['instance']
        name = "TFI18-product-upper-20270101/source/" + key.split('/')[1] + ".json"
        x = json.load(arc.extractfile(name),parse_float=Q)
        assert x["instance_id"] == key
        old = min(t["energy"] for t in x["rows"] if t["bound_type"] == "variational")
        gap = Q(r['U']) - old
        assert gap > Q(4,10)
        print(key, "U minus archived variational minimum", float(gap))
