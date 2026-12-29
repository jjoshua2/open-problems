"""C host for the original square 196 state. Run in transfer/entry."""
from pathlib import Path
import hashlib, subprocess, time, json, os, sys
import numpy as np

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def build():
    subprocess.run(["g++", "-O3", "-fno-math-errno", "-march=native",
                    "-mprefer-vector-width=512", "-fassociative-math", "-fno-signed-zeros",
                    "-fno-trapping-math", "-fopenmp", "-shared", "-fPIC", "-I../../code",
                    "square.cpp", "-o", "square.so"],check=True)
    with np.load("state.npz") as z, open("square.dat","wb") as out:
        K=z['K']
        assert K.shape==z['f'].shape==(196,196) and not np.any(K.diagonal())
        np.testing.assert_array_equal(K,K.T)
        np.testing.assert_array_equal(z['f'],z['f'].T)
        i,j=np.nonzero(np.triu(K))
        assert len(i)==784
        np.asarray([len(K),len(i)],'<i4').tofile(out)
        np.asarray([z[k] for k in ('t','m','s','w')],'<f8').tofile(out)
        for a,t in [(i,'<i4'),(j,'<i4'),(K[i,j],'<f8'),(z['f'],'<f8')]:
            np.asarray(a,t).tofile(out)

def check(bench,parity):
    from qrec_verify.external import _c_host
    f,*_ = _c_host('square.so','square.dat')
    report={'sha256':{p:digest(p) for p in ['state.npz','square.cpp','square.dat','square.so']},
            'threads':os.environ.get("OMP_NUM_THREADS")}
    for name in ['ref-57013','nodes']:
        with np.load(name+".npz") as z:
            x=np.ascontiguousarray(z['x'],np.int8)
            y=f(x)
            np.testing.assert_array_equal(y,f(x[::-1].copy())[::-1])
            delta=y-z['logpsi']
            report[name]=dict(n=len(x),max_log_error=float(np.max(abs(delta.real))),
                              max_phase_error=float(np.max(abs(delta.imag))),order_exact=True)
            assert np.isfinite(y).all() and np.max(abs(delta))<1e-7,report
    if parity:
        import state, jax
        jax.config.update('jax_enable_x64',True)
        weights=dict(np.load("state.npz"))
        reference=jax.jit(state.build(json.loads(Path('instance.json').read_text())))
        rng=np.random.default_rng(960064)
        rnd=np.where(rng.normal(size=(512,196)).argsort(axis=1)<98,1,-1).astype(np.int8)
        blocks=[np.load(name+'.npz')['x'] for name in ['ref-57013','nodes']]+[rnd]
        X=np.ascontiguousarray(np.concatenate(blocks),dtype=np.int8)
        delta=np.asarray(reference(weights,X))-f(X)
        assert np.isfinite(delta).all() and np.max(abs(delta))<1e-7
        assert np.max(abs(delta.imag))==0
        comparison={}
        pos=0
        for key,block in zip(['ref-57013','nodes','random'],blocks):
            d=delta[pos:pos+len(block)]
            comparison[key]=dict(n=len(d),max_log_error=float(np.max(abs(d.real))),
                                 max_phase_error=float(np.max(abs(d.imag))))
            pos+=len(block)
        report['vs_jax']=comparison
        from qrec_verify.hamiltonians import j1j2
        from qrec_verify.instance import per_site_divisor
        inst=json.loads(Path("instance.json").read_text())
        _,H,_=j1j2(14,14,inst['params']['J2'])
        expected=json.loads(Path('../node-test.json').read_text())['truth']
        actual=[]
        for x in blocks[1]:
            y,h=H.get_conn(x)
            logs=f(np.ascontiguousarray(np.vstack([x,y]),np.int8))
            val=h@np.exp(logs[1:]-logs[0])/per_site_divisor(inst)
            assert np.isfinite(val) and abs(val.imag)<1e-9
            actual.append(float(val.real))
        diff=float(np.max(np.abs(np.array(actual)-expected)))
        report['node_energy_per_site']=dict(reference=expected,observed=actual,max_error=diff)
        assert diff<1e-9,report['node_energy_per_site']
    if bench:
        # Use the identical square configurations as throughput.py.
        path=Path("../../acceptance/out")
        x=np.load(path/"hold-57013.npz")['xs'].reshape(-1,196)[:4096].copy()
        x[0]=np.load(path/"panel-22-0.npz")['xs'][26,0]
        x=np.ascontiguousarray(x,np.int8)
        ref=f(x)
        assert np.isfinite(ref).all()
        timings=[]
        for _ in range(5):
            t=time.perf_counter()
            result=f(x)
            timings.append(time.perf_counter()-t)
            np.testing.assert_array_equal(result,ref)
        rate=len(x)/np.median(timings)
        report.update(seconds_4096=timings,median_rows_s=float(rate),
                      proposal_hours=float((256*196*256*16)/rate/3600))
        from qrec_verify.external import load_state
        from qrec_verify.hamiltonians import j1j2
        inst=json.loads(Path("instance.json").read_text())
        _,H,_=j1j2(14,14,inst["params"]["J2"])
        loaded=load_state("c:square.so","square.dat",inst,chunk=8192)
        try:
            assert "transport" in loaded.info
            np.testing.assert_array_equal(loaded.host(x),ref)
            times=[]
            for _ in range(12):
                t=time.perf_counter()
                y=loaded.host(x)
                times.append(time.perf_counter()-t)
                np.testing.assert_array_equal(y,ref)
            rate=len(x)/np.mean(times)
            # 16 nominal burn calls with only 1 sweep each in NetKet 3.22.4.
            # Estimate regular padded energy batches, omit extra callbacks,
            # RNG, setup, checks and time spent in the sampler itself.
            burn=16*196*256*16
            proposals=256*196*256*16
            energy=65536*int(H.max_conn_size)
            total=burn+proposals+energy
            report['isolated']=dict(info=loaded.info,seconds_4096=times,
                                    rows_s=float(rate),max_conn_size=int(H.max_conn_size),
                                    rows_short_burn=burn,rows_production=proposals,
                                    rows_padded_energy=energy,projected_hours=float(total/rate/3600),
                                    min_rate_4h=total/14400,
                                    corrected_burn_alone_hours=float(4096*196*256*16/rate/3600))
        finally:
            loaded.close()
    print(json.dumps(report,indent=2,allow_nan=False))

if __name__=='__main__':
    if '--build' in sys.argv:
        build()
    check('--bench' in sys.argv,'--parity' in sys.argv)
