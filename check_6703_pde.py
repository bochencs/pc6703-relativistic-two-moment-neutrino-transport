"""Independent FLRW spectral redshift and adaptive mixed-cap tests."""
import sys
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import transport as t
print(datetime.now(timezone.utc).isoformat())
def check(x,y,tol=8e-13):
    err=float(np.max(np.abs(x-y)))
    assert err<tol,(err,tol)
    return err

def test_flrw(k):
    def frame(u,x):
        return np.broadcast_to(np.diag([1]+[np.exp(-k*u)]*3),x.shape[:-1]+(4,4))
    dt=.0021
    t0=.4
    w0=np.exp(3*k*t0);w1=np.exp(3*k*(t0+dt))
    z=np.zeros((2,3,4,3))
    eps=np.array([.07,.13,.18,.25,.38,.55,.91,1.5,2.6])
    g=t.slab(frame,t0,z,[.5,.33,.25],eps,dt,.21)
    check(g.W0[...,0],w0);check(g.W1[...,0],w1)
    B=-(w1-w0)/(3*dt)
    check(g.B.p0,B);check(g.B.p,0)
    check(g.B.Q,0)
    n=np.array([2/3,-1/3,2/3])
    check(sum(t.norm(np.cross(t.E[i],n))*A.eval(n) for i,A in enumerate(g.C)),0)
    a=np.arange(8)
    # Each bin may have a different, anisotropic distribution. W has no n dependence.
    m=.41+.13*np.cos(a); f=.04*np.sin(a)[:,None]*n
    M=np.concatenate((m[:,None],f),axis=-1)
    U=np.broadcast_to(w0*M,(2,3,4,8,4)).copy()
    nxt,budget=t.step(U,g)
    # The exact angular map degenerates to the scalar donor-cell stencil for every component.
    donor=np.r_[M[:1],M] if B>0 else np.r_[M,M[-1:]]
    F=B*eps[:,None]**3*donor
    expected=w0*M-dt*np.diff(F,axis=0)/(np.diff(eps**3)[:,None]/3)
    print("FLRW",k,"CFL",float(g.cfl.max()),"error",check(nxt,expected),
          "number",check(budget,dt*(F[-1,0]-F[0,0])))
    # Full occupation remains full despite the changed coordinate volume.
    full=np.zeros_like(U); full[...,0]=w0
    check(t.step(full,g)[0][...,0],w1)
for k in (-.3,.6):
    test_flrw(k)

# Manufacture the limiting affine profile independently by saturating one endpoint.
# Interpolate with a known cap at fixed weighted mass and direction.
rng=np.random.default_rng(90292)
N=1500
def axes():
    x=rng.normal(size=(N,3))
    return x/np.linalg.norm(x,axis=1)[:,None]
v=axes()*rng.uniform(0,.996,size=(N,1))
e=axes()
W=np.c_[np.ones(N),v]
h=rng.uniform(.01,.94,N)
a=t.cap(h,e)
U=t.weighted(W,a)
m=U[:,0]
D=U[:,1:]-m[:,None]*v/3
DC=-np.sum(v*D,axis=1)/(1-np.sum(v*v,axis=1)/3)
DV=3*D-DC[:,None]*v
# max over unit directions of m + lambda*(DC+DV.n) in [0,1].
z=np.linalg.norm(DV,axis=1)
r=np.minimum((1-m)/(z+DC),m/(z-DC))
b=t.affine(m+DC*r,r[:,None]*DV)
theta=rng.uniform(.001,.999,size=N)
mix=tuple(x+(y-x)*theta.reshape((N,)+(1,)*j) for j,(x,y) in enumerate(zip(a,b)))
U=t.weighted(W,mix)
out=t.reconstruct(U,W,dilute=0,closure='affine_cap')
print("legacy mixed cap rank errors",N,[check(x,y) for x,y in zip(out,mix)])
print(datetime.now(timezone.utc).isoformat())
