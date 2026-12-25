"""../run.py as a module: threads from the environment variable KAG_THREADS (default 1), and the compiled two-sided steps of ../../search/fast.py"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE,os.path.join(HERE,'..','..','search'),os.path.join(HERE,'..','..','..','search','joints'),os.environ['KAG_ENT']]
exec(compile(open(os.path.join(HERE,'..','run.py')).read().replace("os.environ[v]='1'","os.environ[v]=os.environ.get('KAG_THREADS','1')"),'run.py','exec'))
import fast; Paths.both=fast.both
SECTORS={S:sectors(S) for S in paths(N).dim}
