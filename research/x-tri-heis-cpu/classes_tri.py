import numpy as np

def classes(L, fcheck=None):
    N=L*L
    def idx(x,y): return (x%L)*L+(y%L)
    # map every pair to canonical by translating site i to (0,0) or (1,0), tracking sign
    lab=np.full((N,N), -1, np.int64)
    sg=np.ones((N,N))
    for i in range(N):
        xi,yi=divmod(i,L)
        for j in range(N):
            xj,yj=divmod(j,L)
            # translate by -yi in a2
            sign=1.0
            y_i, y_j = yi, yj
            x_i, x_j = xi, xj
            for _ in range(yi):
                # inverse of +a2: translating backward
                # forward +a2: sign *= (-1 if y wraps)
                # moving from y to y-1: if current y==0, the forward step wrapped, sign -1
                if y_i==0: sign *= -1
                if y_j==0: sign *= -1
                y_i=(y_i-1)%L; y_j=(y_j-1)%L
            # translate by -xi in a1, sign (-1)^{y_i + y_j} each step, y unchanged
            for _ in range(xi):
                sign *= (-1)**(y_i + y_j)
                x_i=(x_i-1)%L; x_j=(x_j-1)%L
            # now x_i=0, y_i=0
            lab[i,j]=x_j*L + y_j
            sg[i,j]=sign
    u,c=np.unique(lab, return_inverse=True)
    return c.reshape(N,N).astype(np.int32), sg
