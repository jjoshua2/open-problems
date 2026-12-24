"""Same as bidir.py but restricted to blocks with index >= B0 (post-burn-in), for both banks."""
import sys, re
src = open('bidir.py').read()
B0 = int(sys.argv[1])
old = "return [f for f in fs if os.path.exists('cross_local/' + b + '_' + os.path.basename(f))]"
assert old in src
src = src.replace(old, "return [f for f in fs if os.path.exists('cross_local/' + b + '_' + os.path.basename(f)) and int(re.search(r'(\\d+)\\.npz', f).group(1)) >= %d]" % B0)
src = "import re\n" + src
sys.argv = [sys.argv[0], "0"]
exec(compile(src, "bidir_burn", "exec"))
