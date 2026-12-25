import sys,hashlib
from oracle import Cap, DATA, check, json, np, Path, read, th
from gas import Gas
th.set_num_threads(1)
th.set_num_interop_threads(1)
out=[]
for run,trial in [("T","D"),("F","Smooth")]:
    name="gridG128r30"+trial
    for tw in range(2):
        k="gridG128r30"+run+"1"+str(tw)
        job=read(k)
        assert job["fit"]==name and job["valid"] and job["tw"]==tw
        assert hashlib.sha256((DATA / (name+".json")).read_bytes()).hexdigest()==json.load(open("grid/data/integrity.json"))[k]["modelSHA256"]
        cap=Cap(tw,name)
        s=Gas(128,tw,"gasP",name,30)
        np.testing.assert_array_equal(s.p,job["p"])
        np.testing.assert_allclose(job["occupied"],cap.k.numpy(),atol=1e-13,rtol=0)
        idx=3,job["count"]//2
        with np.load(Path(sys.argv[1],k+".npz")) as d:
            test=("fresh",k,idx,d["x"][idx],d["rows"][idx])
        a=check(cap,tw,test,{name:s})
        print(name,tw,a["failures"],a["absError"]["energy"],flush=True)
        out.append(a)
        Path("grid/data/refitChecks.json").write_text(json.dumps(out,indent=1,allow_nan=False))
        assert not a["failures"]
