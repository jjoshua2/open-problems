# SPDX-License-Identifier: Apache-2.0
"""Taylor expansion of the finite coordinate estimator in eight spin displacement shells."""
from itertools import product
from pathlib import Path
import sys
import numpy as np
from scipy.special import erfc
from spin_flow import N, DEN, FIT, k, norm, mask, counts, spin, basis, read, refit, SHELLS
from move import I,J,G,w,L

ROOT = Path("response-results")
freq = 2*np.pi*np.sqrt(SHELLS)
signs = spin[I]*spin[J]
inc = np.eye(N)[I]-np.eye(N)[J]
mode_matrix = ((k[:,:,None]*k[:,None,:]/norm[:,None,None]).reshape(-1,4)[:,:,None]
               * (mask/counts)[:,None,:]).reshape(len(k),32)/N
cos_tensor = (G[:,:,None]*G[:,None,:]).reshape(-1,4)


def coulomb(y,u):
    """Derivatives of V(y+u t) by pair separations, with the same Ewald cutoffs as move.py."""
    d = y[:,I]-y[:,J]
    d -= np.rint(d)
    du = u.reshape(-1,N,2,8)
    v = du[:,I]-du[:,J]
    phase = d@G.T
    grad = (-2*np.sin(phase)*w)@G
    hess = ((-2*np.cos(phase)*w)@cos_tensor).reshape(*d.shape,2)
    for m,n in product(range(-2,3),repeat=2):
        r = d+np.array([m,n])
        r2 = (r*r).sum(-1)
        a = 3.5
        b = 2*a/np.sqrt(np.pi)*np.exp(-a*a*r2)
        p = -(erfc(a*np.sqrt(r2))/np.sqrt(r2)+b)/r2
        h = (2*a*a*b-3*p)/r2
        grad += p[...,None]*r
        hess += h[...,None,None]*r[...,None]*r[...,None,:]
        hess[:,:,0,0] += p
        hess[:,:,1,1] += p
    lin = np.einsum("npi,npij->nj",grad,v)
    quad = np.einsum("npik,npij->nkj",v,hess@v)
    return lin/(N*L),quad/(N*L)


def gram(a,b):
    return a.transpose(0,2,1)@b


def derivatives(y,g):
    """Return first and second derivatives of log weight and local correction."""
    f,df,_ = basis(y)
    u = -df/(2*counts*freq)
    v1,v2 = coulomb(y,u)
    phase = (y[:,I]-y[:,J])@k.T
    dphase = (g.reshape(-1,N,2)[:,I]-g.reshape(-1,N,2)[:,J])@k.T
    # Off-diagonal 2x2 blocks, excluding sign from the graph Laplacian.
    a = ((np.cos(phase)*signs[None,:,None])@mode_matrix)
    b = ((-np.sin(phase)*dphase*signs[None,:,None])@mode_matrix)
    diag = abs(inc.T)@a
    diag_g = abs(inc.T)@b
    def flat(z):
        return z.reshape(len(y),-1,8)
    aa = 2*gram(flat(a),flat(a))+gram(flat(diag),flat(diag))
    ab = 2*gram(flat(a),flat(b))+gram(flat(diag),flat(diag_g))
    diff = g.reshape(-1,N,2)[:,I]-g.reshape(-1,N,2)[:,J]
    bg = np.einsum("npijk,npj->npik",a.reshape(len(y),-1,2,2,8),diff)
    bg = (inc.T@bg.reshape(len(y),-1,16)).reshape(len(y),52,8)
    tr = f*freq/counts
    dtr = df*(freq/counts)
    c1 = v1-np.einsum("nki,nk->ni",2*bg+dtr,g)/DEN
    c2 = v2+(6*gram(bg,bg)+ab+ab.transpose(0,2,1))/DEN
    # Amplitude perturbation exp(f d) lives on y. Integrating it by parts
    # leaves a positive gradient penalty and a cross term with the metric.
    l1 = np.concatenate([2*f,tr],1)
    l2 = np.zeros((len(y),16,16))
    l2[:,8:,8:] = -aa
    first = np.zeros_like(l1)
    first[:,8:] = c1
    second = np.zeros_like(l2)
    second[:,:8,:8] = 2*gram(df,df)/DEN
    # For A=I, the amplitude change cancels the dtr cross term from h dot grad log W
    # against the derivative of W in the weighted integration by parts.
    second[:,:8,8:] = -4*gram(df,bg)/DEN
    second[:,8:,:8] = second[:,:8,8:].transpose(0,2,1)
    second[:,8:,8:] = c2
    return l1,l2,first,second


def reduce(seed):
    b, = [b for b in FIT if seed in FIT[b]]
    energy,x,g,d = read(b,seed)
    out = []
    for j in range(0,len(x),64):
        sl = slice(j,j+64)
        y = x[sl]
        log,e,h = refit(y,g[sl],d)
        vals = derivatives(y,h)
        out.append((np.exp(log),energy.ravel()[sl]+e,*vals))
    w0,e,l,ll,c,cc = map(np.concatenate,zip(*out))
    w0 /= w0.mean()
    z = l-(w0@l)/len(l)
    e -= w0@e/len(e)
    outer = z[:,:,None]*z[:,None,:]
    grad = c+e[:,None]*z
    cross = c[:,:,None]*z[:,None,:]
    hess = cc+cross+cross.transpose(0,2,1)+e[:,None,None]*(outer+ll)
    np.savez(ROOT/f"response_{seed}.npz",force=w0@grad/len(e),
             h=np.einsum("i,ijk->jk",w0,hess)/len(e),
             cov=np.einsum("i,ijk->jk",w0,outer)/len(e))


if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True)
    reduce(int(sys.argv[1]))
