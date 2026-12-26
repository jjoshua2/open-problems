"""carry a state of one cell to another density: every number times (rs/rs0)^0.7. usage: scale.py in rs0 rs out"""
import sys
f=(float(sys.argv[3])/float(sys.argv[2]))**0.7; o=open(sys.argv[4],'w')
for l in open(sys.argv[1]):
    w=l.split(); o.write(l if l[0]=='#' else ' '.join(w[:-1])+' %.12g\n'%(float(w[-1])*f))
