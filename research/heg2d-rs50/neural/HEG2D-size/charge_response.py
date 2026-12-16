# SPDX-License-Identifier: Apache-2.0
"""Prediction API. No target measurements. Use source env.sh after compiling the branch."""
import numpy as np
from base import box
from spin_response import theory
from wave_width import price

def susceptibility(cell):
    """Derivative of (M,A,I) w.r.t. N times each of the eight charge coefficients."""
    t=theory(cell)
    v,h,A,w=1/t['S'],t['H'],t['A'],t['w']
    x=v-1-A
    j=(1+h/8)**-8
    def f(l):return .5*l*((v/(1+l*x))**2-1)
    m=w*(f(j)-f(j*j))
    return np.stack([m,-m,np.zeros_like(m)])

def change(cell,delta_p):
    """Small input change at fixed nodes in checkpoint units. Returns µHa/e."""
    return susceptibility(cell)@(box(cell)[0]*np.asarray(delta_p))

def cheapest(cell,motion):
    """Minimum diagonal kinetic norm coefficients for a requested small motion contrast."""
    t=theory(cell)
    v=susceptibility(cell)[0]
    b=v/(t['w']*t['S'])
    return motion*b/(v@b)/box(cell)[0]

def transport(cell,reference_radius,source_cost,source_log_slope,project=False):
    """Same size and spin, same transfer path. Supply source (M,A,I) and d/d log rs."""
    c=np.asarray(source_cost)[:3]
    s=np.asarray(source_log_slope)[:3]
    r=box(cell)[1]
    I=price(cell,r,'quadrature')
    slope=(s-c*s[2]/c[2])/c[2]
    if project:
        p=np.array([1.,-1.,0.])
        slope=.5*p*(p@slope)
    return I*(c/c[2]+np.log(r/reference_radius)*slope)
