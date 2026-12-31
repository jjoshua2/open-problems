# proves the stored 8x8 certificate with the main files (read only)
import sys; sys.path.insert(0,'/home/user/open-problems/research/proved-bounds/squares'); sys.dont_write_bytecode=True
import certify; certify.replay("square",8,"1/2")
