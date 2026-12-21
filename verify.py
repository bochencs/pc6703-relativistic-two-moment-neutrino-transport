"""Independent Hamiltonian derivative, exact solutions and closure checks.
Run with a single BLAS thread. See PROOF.md for test definitions.
"""
from transport import *
from datetime import datetime, timezone
import time, platform
def now():
    return datetime.now(timezone.utc).isoformat()
def vmax(x):
    return np.max(np.abs(x))
def grid(N):
    shape=np.broadcast_to(N,(3,))
    dx=2*np.pi/shape
    x=np.stack(np.meshgrid(*[(np.arange(j)+.5)*d for j,d in zip(shape,dx)],indexing='ij'),-1)
    return x,dx
def frame(lapse,shift,scales,v):
    O=np.zeros(lapse.shape+(4,4))
    O[...,0,0]=1/lapse;O[...,0,1:]=-shift/lapse[...,None]
    O[...,1:,1:]=E/scales[...,None,:]
    g=1/np.sqrt(1-dot(v,v))
    B=np.empty_like(O)
    B[...,0,0]=g
    B[...,0,1:]=B[...,1:,0]=g[...,None]*v
    B[...,1:,1:]=E+(g*g/(1+g))[...,None,None]*outer(v,v)
    return B@O
def strong(t,Z):
    x,y,z=np.moveaxis(Z,-1,0)
    a=1+.11*np.sin(t+y)*np.cos(z)
    b=np.stack((.07*np.cos(x+t),-.08*np.sin(y+z-t),.055*np.cos(x-z+t)),-1)
    scales=np.exp(np.stack((.12*np.sin(y+t),.15*np.cos(z-t),.1*np.sin(x+t)),-1))
    v=np.stack((.78+.07*np.sin(y+2*t),.22*np.sin(z-x+t),.16*np.cos(x+y-t)),-1)
    return frame(a,b,scales,v)

def canonical(t,X,K):
    """Coordinate-time Hamiltonian and comoving energy and direction.
    Inputs X,K component first. Analytic for complex-step differentiation.
    No use of the transport tetrad, its derivatives or its connection.
    """
    x,y,z=X
    k,l,m=K
    q=k*np.exp(-.12*np.sin(y+t))
    r=l*np.exp(-.15*np.cos(z-t))
    s=m*np.exp(-.10*np.sin(t+x))
    u=np.sqrt(q*q+r*r+s*s)
    H=(1+.11*np.cos(z)*np.sin(y+t))*u-.07*k*np.cos(t+x)
    H+=.08*l*np.sin(z+y-t)-.055*m*np.cos(t+x-z)
    vx=.78+.07*np.sin(2*t+y)
    vy=.22*np.sin(t+z-x)
    vz=.16*np.cos(y+x-t)
    vg=np.sqrt(1-vx*vx-vy*vy-vz*vz)
    energy=(u-vx*q-vy*r-vz*s)/vg
    b=(energy+u)/(1+vg)
    return H,energy,np.array([q-b*vx,r-b*vy,s-b*vz])/energy
def reference(t,X,K,tiny=1e-24):
    _,energy,n=canonical(t,X,K)
    h=1j*tiny
    dK=[];dX=[]
    for e in E:
        d=e[:,None,None,None,None]
        dK.append(-canonical(t,X+h*d,K)[0].imag/tiny)
        dX.append(canonical(t,X,K+h*d)[0].imag/tiny)
    dX=np.array(dX);dK=np.array(dK)
    _,ep,nn=canonical(t+h,X+h*dX,K+h*dK)
    return (energy,np.moveaxis(n,0,-1),np.moveaxis(dX,0,-1),
            ep.imag/tiny,np.moveaxis(nn.imag/tiny,0,-1))
def transport_coefficients():
    print('Hamiltonian comparison',now())
    prior=1e3
    for N in [4,8,16,32]:
        x,dx=grid(N);dt=.017/N;t=.37
        g=slab(strong,t-dt/2,x,dx,[.6,1.2],dt,1/N)
        X=np.moveaxis(x[...,None,:],-1,0)
        q,r,s=X
        K=np.stack([.45+.4*np.cos(s),-.8+.6*np.sin(q-r),1.2+.9*np.sin(r+s)],0)
        eps,n,D,Eref,Nref=reference(t,X,K)
        e=strong(t,x[...,None,:])
        W=coeff(e,0)
        w=W[...,0]+dot(W[...,1:],n)
        A=np.stack([coeff(e,j) for j in (1,2,3)],-2)
        xe=(A[...,0]+mv(A[...,1:],n))/w[...,None]
        creal=np.stack([P.eval(n) for P in g.C],-1)
        B=eps*g.B.eval(n)/w
        S=np.cross(creal,n)/w[...,None]
        em=np.mean((Eref-B)**2)**.5
        sn=np.mean(norm(Nref-S)**2)**.5
        assert vmax(xe-D)<4e-14 and vmax(norm(n)-1)<5e-14
        raw=g.raw.bound().max()
        corr=g.corrected.bound().max()
        assert corr<3e-13 and em+sn<prior
        prior=em+sn
        print(N,'max raw',raw,'max corrected',corr,'dx max',vmax(xe-D),
              'E RMS',em,'n RMS',sn,'max CFL',g.cfl.max(),now(),flush=True)
    assert prior<.015

def closure_tests():
    rng=np.random.default_rng(13291)
    n=10000
    d=rng.normal(size=(n,3));d/=norm(d)[:,None]
    v=rng.normal(size=(n,3));v*=rng.uniform(0,.999,(n,1))/norm(v)[:,None]
    W=vector(np.ones(n),v)
    h=rng.random(n)
    r_fd=10.**rng.uniform(-2.,1.2,size=n)
    a0_fd=np.clip(-r_fd*rng.uniform(-1.,1.,size=n),-12.,12.)
    alp_fd=np.concatenate((a0_fd[:,None],r_fd[:,None]*d),axis=-1)
    fd_u=fd_tensors(alp_fd)[0]
    for tag,u,cl in [('random cap',cap(h,d),'maxent'),
                     ('interior M1-FD',fd_u,'maxent'),
                     ('thin cap',cap(h*1.e-20,d),'maxent'),
                     ('vacancy',cap(1-h*.001,d),'maxent'),
                     ('legacy affine',affine(h,d*np.minimum(h,1-h)[:,None]),'affine_cap')]:
        U=weighted(W,u)
        start=time.perf_counter()
        r=reconstruct(U,W,closure=cl)
        cost=time.perf_counter()-start
        den=h*1.e-20 if tag=='thin cap' else np.ones(n)
        errs=[vmax((x-y)/den.reshape((-1,)+(1,)*i)) for i,(x,y) in enumerate(zip(r,u))]
        print(tag,'errors',errs,'second/cell',cost/n,now())
        assert max(errs)<2e-12
    for v in [np.array([0.,0.,0.]),np.array([-.1,.5,.731])]:
        for th in [.2,.5,.95]:
            d=np.array([0.,0.,1.])
            u=cap(np.array(th),d)
            W=np.r_[1.,v]
            U=weighted(W,u)
            bad=U.copy()
            bad[1:]+=.0001*d
            try:reconstruct(bad,W)
            except ValueError:continue
            raise AssertionError('infeasible ray')
    w=np.r_[1.,0.,0.,0.]
    u=np.r_[1e-20,0.,0.,1e-20]
    m,j,q,k=reconstruct(u,w)
    assert abs(k[2,2,2]/1e-20-1)<1.e-14
    print('smallest extreme',m,j[2],q[2,2],k[2,2,2],now())
def budget(U,V,g,boundary):
    a=np.sum(U[...,0]*g.weight)
    b=np.sum(V[...,0]*g.weight)
    return abs(b-a+np.sum(boundary))/(a if a!=0 else 1)
def evolution():
    rng=np.random.default_rng(4302)
    x,dx=grid((7,6,5))
    eps=np.r_[0.,np.geomspace(.25,3.,9)]
    dt=.00165
    initial=slab(strong,.27,x,dx,eps,dt,.18)
    shape=x.shape[:3]+(len(eps)-1,)
    w=np.broadcast_to(initial.W0,shape+(4,))
    h=rng.uniform(0,1,shape)
    h.ravel()[::7]=0.;h.ravel()[1::7]=1.;h.ravel()[2::7]=.999
    d=rng.normal(size=shape+(3,));d/=norm(d)[...,None]
    U=weighted(w,cap(h,d))
    maximum=maxbudget=maxres=maxfull=maxcfl=0.
    tic=time.perf_counter()
    for q in range(20):
        g=initial if q==0 else slab(strong,.27+dt*q,x,dx,eps,dt,.18)
        maxcfl=max(maxcfl,g.cfl.max())
        if q==0:
            for state in [0.,1.]:
                V,b=step(full(w)*state,g)
                err=vmax(V-state*full(g.W1))
                print('extreme',state,'err',err,'relative budget',budget(full(w)*state,V,g,b))
                assert err<3e-14
            V,b=step(U,g)
            Vc,bc=step(full(w)-U,g)
            maxfull=vmax(V+Vc-full(g.W1))
            assert maxfull<4e-14
            V,b=step(U,g)
            W=collide(V,g,0.,0.,3.)
            assert np.array_equal(V[...,0],W[...,0])
            reconstruct(W,g.W1)
            W=collide(V,g,1.2,2.5,5.)
            reconstruct(W,g.W1)
            print('complement error',maxfull,'both collision tests passed',now())
            try:collide(V,g,1e5,0.,0.)
            except ValueError:pass
            else:raise AssertionError('CFL expected')
        V,b=step(U,g)
        maxbudget=max(maxbudget,budget(U,V,g,b))
        u=reconstruct(V,g.W1)
        maxres=max(maxres,vmax(weighted(g.W1,u)-V))
        U=V
    print('mixed evolution 20 steps','max CFL',maxcfl,'max budget',maxbudget,
          'max residual',maxres,'wall time (incl checks)',time.perf_counter()-tic,now())
    assert maxres<3e-14 and maxbudget<6e-15
    tic=time.perf_counter()
    for _ in range(10):
        # Repeat the same full non-affine initial step for a cost measurement.
        Z,_=step(weighted(w,cap(h,d)),initial)
    print('streaming with cap initialization sec/cell',
          (time.perf_counter()-tic)/10/h.size,'cells',h.size,now())

def conformal(t,Z):
    x,y,z=np.moveaxis(Z,-1,0)
    a=np.exp(.12*np.sin(x+y-1.3*t)+.08*np.cos(z+x+.7*t))
    v=np.stack((.24*np.sin(y+2*t),.20*np.cos(z-t),.18*np.sin(x+2*y+t)),-1)
    return frame(a,0*v,a[...,None]*np.ones(3),v)
def exact(t,x,eps):
    """f=0.5-0.12 p_0, from a conformal Killing field.
    Return number-weighted spectral bin means at coordinate cell centers."""
    e=conformal(t,x[...,None,:])
    Ebar=.75*np.diff(eps**4)/np.diff(eps**3)
    a2=1/(e[...,0,0]**2-dot(e[...,1:,0],e[...,1:,0]))
    c=.5+.12*Ebar*a2*e[...,0,0]
    d=.12*(Ebar*a2)[...,None]*e[...,1:,0]
    assert np.all((c-norm(d)>0)&(c+norm(d)<1))
    return affine(c,d)
def conformal_nonaffine(t,Z):
    x,y,z=np.moveaxis(Z,-1,0)
    a=np.exp(.12*np.sin(x+y-1.3*t)+.08*np.cos(z+x+.7*t))
    v=np.stack((.48*np.sin(y+2*t),.36*np.cos(z-t),.30*np.sin(x+2*y+t)),-1)
    return frame(a,0*v,a[...,None]*np.ones(3),v)
def exact_nonaffine_fd(t,x,eps):
    """Exact non-affine Fermi-Dirac solution f = 1/(1 + exp(c0 - gamma0*p_t))
    using the conformal Killing constant p_t. Returns exact bin-averaged moments
    (reference quadrature is used only to integrate the analytical solution over eps)."""
    e=conformal_nonaffine(t,x[...,None,:])
    a2=1/(e[...,0,0]**2-dot(e[...,1:,0],e[...,1:,0]))
    c0=-1.8; g0=2.8
    # 4-point Gauss-Legendre in energy bin [eps_-, eps_+] (exact to ~1e-13 for smooth bin average)
    zq,wq=np.polynomial.legendre.leggauss(4)
    lo=eps[:-1]; hi=eps[1:]
    w_eps=np.diff(eps**3)/3.
    M_acc=None
    for zn,wn in zip(zq,wq):
        ep=.5*(lo+hi)+.5*(hi-lo)*zn
        wt=.5*(hi-lo)*wn*(ep**2)/w_eps
        # alpha = (-c0 - g0*ep*a^2*e_{0t}, -g0*ep*a^2*e_{it}) -> f = 1/(1+exp(-alpha.l))
        # Here e[...,0,0]=e_0^t, e[...,1:,0]=e_i^t, and p_t = -ep*a^2*(e_0^t + e_i^t n^i)
        fac=(g0*ep)*a2
        a0=-c0-fac*e[...,0,0]
        av=-fac[...,None]*e[...,1:,0]
        alp=vector(a0,av)
        M_pt=fd_tensors(alp)[0]
        if M_acc is None:
            M_acc=[x_m*wt.reshape((1,1,1,-1)+(1,)*k) for k,x_m in enumerate(M_pt)]
        else:
            for k,x_m in enumerate(M_pt):
                M_acc[k]+=x_m*wt.reshape((1,1,1,-1)+(1,)*k)
    return tuple(M_acc)
def conformal_nonaffine_run():
    prior=10.
    for N in (4,8,12,16):
        x,dx=grid(N)
        eps=np.linspace(0,1.8,N+1)
        ext=np.r_[eps[-1],eps[-1]+eps[1]]
        dt=.024/N
        t=.25
        initial=slab(conformal_nonaffine,t,x,dx,eps,dt,1/N)
        U0=weighted(initial.W0,exact_nonaffine_fd(t,x,eps))
        # Verify genuinely non-affine initial cells (violating |d0| <= min(c, 1-c))
        v0=initial.W0[...,1:]/initial.W0[...,0:1]
        m0=U0[...,0]/initial.W0[...,0]; j0=U0[...,1:]/initial.W0[...,0:1]
        c_aff=(m0-dot(v0,j0))/(1-dot(v0,v0)/3)
        d_aff=3*j0-c_aff[...,None]*v0
        nonaff_frac=float(np.mean(norm(d_aff)>np.minimum(c_aff,1-c_aff)))
        assert nonaff_frac>0.35
        U=U0.copy()
        maxbudget=maxcfl=0.
        tic=time.perf_counter()
        for q in range(N):
            g=initial if q==0 else slab(conformal_nonaffine,t,x,dx,eps,dt,1/N)
            maxcfl=max(maxcfl,g.cfl.max())
            V,b=step(U,g,hi=exact_nonaffine_fd(t,x,ext),closure='maxent')
            maxbudget=max(maxbudget,budget(U,V,g,b))
            t+=dt;U=V
        target=weighted(g.W1,exact_nonaffine_fd(t,x,eps))
        err=np.abs(U-target)/g.W1[...,0:1]
        avg=np.mean(np.sum(err*g.weight[:,None],-2),axis=(0,1,2))/g.weight.sum()
        print('conformal_nonaffine(maxent)',N,'steps',N,'nonaff_frac',round(nonaff_frac,3),
              'CFL',maxcfl,'budget',maxbudget,'mean errors',avg,'max abs',vmax(err),
              'wall time',time.perf_counter()-tic,now(),flush=True)
        assert avg.sum()<prior and maxbudget<7e-15
        prior=avg.sum()
    assert prior<.012
def conformal_run():
    prior=10.
    for N in (4,8,12,16):
        x,dx=grid(N)
        eps=np.linspace(0,1.8,N+1)
        ext=np.r_[eps[-1],eps[-1]+eps[1]]
        dt=.06/N
        t=.25
        initial=slab(conformal,t,x,dx,eps,dt,1/N)
        U=weighted(initial.W0,exact(t,x,eps))
        maxbudget=maxcfl=0.
        tic=time.perf_counter()
        for q in range(N):
            g=initial if q==0 else slab(conformal,t,x,dx,eps,dt,1/N)
            maxcfl=max(maxcfl,g.cfl.max())
            V,b=step(U,g,hi=exact(t,x,ext),closure='affine_cap')
            maxbudget=max(maxbudget,budget(U,V,g,b))
            t+=dt;U=V
        target=weighted(g.W1,exact(t,x,eps))
        err=np.abs(U-target)/g.W1[...,0:1]
        avg=np.mean(np.sum(err*g.weight[:,None],-2),axis=(0,1,2))/g.weight.sum()
        print('conformal_affine(legacy)',N,'steps',N,'CFL',maxcfl,'budget',maxbudget,
              'mean errors',avg,'max abs',vmax(err),'wall time',time.perf_counter()-tic,now(),flush=True)
        assert avg.sum()<prior and maxbudget<7e-15
        prior=avg.sum()
    assert prior<.004
if __name__=='__main__':
    print(now(),platform.platform(),np.__version__)
    transport_coefficients()
    closure_tests()
    evolution()
    conformal_nonaffine_run()
    conformal_run()
    print('PASS',now())

