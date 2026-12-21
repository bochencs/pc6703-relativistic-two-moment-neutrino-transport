"""Uniform emitting spheres at rest and in moving frames.
Quadrature is only for obtaining external reference data, not transport.
"""
from transport import *
from verify import now,vmax
from itertools import product
from numpy.polynomial.legendre import leggauss
def angles(r,N,boost):
    # Conjugate symmetry and a square substitution at the limb.
    q,w=leggauss(N)
    if r<1:
        z=q; wt=w/2
        ell=r*z+np.sqrt(1-r*r*(1-z*z))
    else:
        u=(1+q)/2
        edge=np.sqrt(1-1/r**2)
        z=edge+(1-edge)*u**2
        wt=w*(1-edge)*u/2
        ell=2*r*u*np.sqrt((1-edge)*(z+edge))
    phi=(2*np.pi/N)*np.arange(N)
    a=np.sqrt(1-z*z)
    n=np.stack([np.outer(a,np.cos(phi)),np.outer(a,np.sin(phi)),z[:,None]+0*phi],-1)
    g=1/np.sqrt(1-boost@boost)
    doppler=1/(g*(1-dot(n,boost)))
    direction=doppler[...,None]*n-(g/(1+g))*(1+doppler)[...,None]*boost
    assert vmax(norm(direction)-1)<5e-14
    return direction,wt[:,None]*doppler**2/N,ell[:,None],doppler
def sphere_data(N):
    cases=list(product((.2,3.,20.),(.05,2.,8.)))
    labels=[];results=[]
    for r in [0.,.5,.95,1.,1.05,2.,5.]:
        for v in [np.array([0.,0.,0.]),np.array([0.,0.,-.8]),np.array([.7,0.,.4])]:
            n,w,ell,D=angles(r,N,v)
            B=np.concatenate([np.ones(n.shape[:-1]+(1,)),n],axis=-1)
            # Moments through cubic via the flattened l^3 tensor
            b=np.einsum('...i,...j,...k->...ijk',B,B,B).reshape((-1,64))
            f=np.stack([-np.expm1(-opacity*ell)/(1+np.exp(D*energy-3)) for opacity,energy in cases])
            results.extend(((w*f).reshape((len(cases),-1))@b).reshape((-1,4,4,4)))
            labels.extend((r,tuple(v),*x) for x in cases)
    H=np.stack(results)
    W=np.stack([np.r_[1.,v] for r,v,p,b in labels])
    W/=np.sqrt(1-dot(W[:,1:],W[:,1:]))[:,None]
    return labels,W,(H[:,0,0,0],H[:,0,0,1:],H[:,0,1:,1:],H[:,1:,1:,1:])
def rel(x,m):
    return np.sqrt(np.sum(x.reshape((len(m),-1))**2,axis=1))/m
def test():
    print(now(),np.__version__)
    labels,W,U=sphere_data(160)
    lo=sphere_data(96)[2]
    check=[max(rel(x-y,U[0])) for x,y in zip(U,lo)]
    print(len(labels),'reference N=96 vs 160, relative differences',check)
    assert max(check)<5e-10
    y=weighted(W,U)
    V=reconstruct(y,W,closure='maxent')
    err=np.stack([rel(x-z,U[0]) for x,z in zip(V,U)])
    print('closure maxent max input residual',vmax(weighted(W,V)-y),
          'mean',err.mean(axis=1),'median',np.median(err,axis=1),'max',err.max(axis=1))
    for v in {(r[1]) for r in labels}:
        sel=[i for i,k in enumerate(labels) if k[1]==v]
        print(' v',np.array(v),'mean',err[:,sel].mean(axis=1),'max',err[:,sel].max(axis=1))
    for j in [2,3]:print(' worst moment',j,labels[np.argmax(err[j])])
    for level in [0,.5,1]:
        V=reconstruct(y,W,dilute=level,closure='affine_cap')
        err=np.stack([rel(x-z,U[0]) for x,z in zip(V,U)])
        print('legacy affine_cap dilute',level,'max input residual',vmax(weighted(W,V)-y),
              'mean',err.mean(axis=1),'median',np.median(err,axis=1),'max',err.max(axis=1))
        for v in {(r[1]) for r in labels}:
            sel=[i for i,k in enumerate(labels) if k[1]==v]
            print(' v',np.array(v),'mean',err[:,sel].mean(axis=1),'max',err[:,sel].max(axis=1))
        for j in [2,3]:print(' worst moment',j,labels[np.argmax(err[j])])
    # Random homogeneous cones in the source frame. Compare to exact formulas.
    rng=np.random.default_rng(10429)
    n=12000
    H=rng.random(n)/2
    d=rng.normal(size=(n,3));d/=norm(d)[:,None]
    dilution=rng.random(n)
    u=tuple(z*dilution.reshape((n,)+(1,)*i) for i,z in enumerate(cap(H,d)))
    W=np.r_[1.,0.,0.,0.]
    for level in [0,.5,1]:
        z=reconstruct(weighted(W,u),W,dilute=level,closure='affine_cap')
        errors=[max(rel(x-y,u[0])) for x,y in zip(z,u)]
        print('legacy homogeneous cones',level,'max relative errors',errors)
        if level==1:assert max(errors)<2e-12
    print('PASS',now())
if __name__=='__main__':test()

