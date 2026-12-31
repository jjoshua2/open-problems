import sys
sys.path.insert(0, "/tmp/brk_c")
from ed_test import *
b4 = load(["box4_U8_n0875", "box4_U8_n1"])
run(4, 4, False, 1, 1, 0.17, 3.3, b4)
run(4, 4, False, 2, 1, 0.17, 3.3, b4)
run(4, 4, True, 2, 1, 0.17, 3.3, b4)
run(4, 4, False, 2, 2, 0.0, 8.0, b4)
run(4, 4, True, 2, 2, 0.0, 8.0, b4)
run(4, 5, True, 2, 1, -0.3, 5.0, b4)
