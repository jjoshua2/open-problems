"""Release the small set of Q-06 coordinates needed to repeat the cap audit."""
import json,hashlib
from pathlib import Path
from oracle import samples, Cap, DEFAULT_BANKS, th


def export():
    th.set_num_threads(1)
    th.set_num_interop_threads(1)
    old=json.loads(Path("grid/data/oracle.json").read_text())
    rows=[]
    for t in range(2):
        for case,key,idx,x,y in samples(Cap(t,"cap128"),t,DEFAULT_BANKS):
            obs=old["cases"][len(rows)]
            sha=hashlib.sha256(x.tobytes()).hexdigest()
            assert obs["case"]==case and obs["coordinatesSHA256"]==sha and key==obs["bank"]
            rows.append(dict(t=t,case=case,key=key,index=idx,x=x.tolist(),
                             row=y.tolist() if y is not None else None,sha256=sha))
    assert len(rows)==8
    Path("grid/data/fixtures.json").write_text(json.dumps(rows,allow_nan=False)+"\n")
    print("verified all eight original fixture hashes",flush=True)


if __name__=="__main__":
    export()
