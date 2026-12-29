"""Supplementary CPU tests for a slow host. Pass the verifier root. No changes to upstream tests."""
import pathlib, subprocess, sys, tempfile
root = pathlib.Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory(dir=root) as d:
    out = pathlib.Path(d)
    tests = []
    for mod,case in [('isolation','test_state_cannot_patch_the_scorer_or_forge_files'),('score','test_cli')]:
        path = root / 'tests' / ('test_'+mod+'.py')
        t = path.read_text()
        if mod=='isolation':
            assert t.count('"--max-hours", "0.05"')==1
            t=t.replace('"--max-hours", "0.05"', '"--spin-burn", "8", "--max-hours", "0.05"')
        else:
            assert t.count('"--max-hours", "0.2"')==2
            t=t.replace('"--max-hours", "0.2"', '"--spin-burn", "8", "--max-hours", "0.2"')
            assert t.count('result["n_burn"] == SC.SPIN["n_burn"]')==1
            t=t.replace('result["n_burn"] == SC.SPIN["n_burn"]', 'result["n_burn"] == 8 and result["full_budget"] is False and result["evidence"] == "screen"')
        p=out/('screen_'+mod+'.py')
        p.write_text(t)
        tests.append(str(p)+'::'+case)
    sys.exit(subprocess.call([sys.executable,'-m','pytest','-vs',*tests],cwd=root))
