import sys
sys.path.insert(0, "/tmp/brk_c")
from ed_test import *
b5 = load(["U8_n0875","U8_tm02_n0875","U8_n1","U12_n0875","U12_tm05_n0875","U12_tp025_n0875","U4_n0875","U4_n1","U6_n1","U2_n1"])
run(5, 5, False, 1, 1, -0.3, 4.0, b5)
run(5, 5, True, 2, 1, 0.25, 12.0, b5)
run(5, 6, True, 1, 1, -0.5, 12.0, b5)
