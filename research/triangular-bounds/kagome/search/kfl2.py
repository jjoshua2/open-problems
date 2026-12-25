"""The parts of run.py as a module, for the fits and tests here.  Threads come from the environment variable KAG_THREADS (default 1)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
exec(compile(''.join(open(os.path.join(HERE, 'part%d.py' % k)).read() for k in (1, 3, 2)).replace("os.environ[v]='1'", "os.environ[v]=os.environ.get('KAG_THREADS','1')"), 'parts', 'exec'))
SECTORS = {S: sectors(S) for S in paths(N).dim}
