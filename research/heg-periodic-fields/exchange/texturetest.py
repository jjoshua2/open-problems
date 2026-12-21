"""Apply exactly the earlier local exchange, disjoint hexatic, and connected-axis tests."""
from common import *
import texture,connected
texture.dest=out
connected.dest=out
def check(tag):
    texture.run(tag)
    c=connected.connected(tag)
    dump('axis'+tag,c)
if __name__=='__main__':
    for t in sys.argv[1:]:check(t)
