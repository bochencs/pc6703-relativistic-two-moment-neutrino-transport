"""Compare the stiff update with its limits and implicit Euler at rest."""
from transport import *
from verify import grid,now,strong,vmax
from types import SimpleNamespace

def tests():
    print(now())
    rng=np.random.default_rng(4506)
    x,dx=grid([5,6,7])
    eps=np.linspace(0,1.4,13)
    g=slab(strong,.36,x,dx,eps,.001,.3)
    shape=x.shape[:3]+(len(eps)-1,)
    W=g.W1
    h=rng.uniform(0,1,shape)
    h.ravel()[::5]=0.;h.ravel()[1::5]=1.
    d=rng.normal(size=shape+(3,));d/=norm(d)[...,None]
    U=weighted(W,cap(h,d))
    count=0;err=0.
    for j in np.arange(-12,17,2):
        scale=10.**j/g.dt
        for rates in [(0.,0.,scale),(.4*scale,.6*scale,0.),(scale,0.,scale),
                      (0.,scale,scale),(.4*scale,.6*scale,scale),(1.,3.,scale)]:
            V=relax(U,g,*rates)
            if not any(rates[:2]):assert np.array_equal(V[...,0],U[...,0])
            z=reconstruct(V,W)
            err=max(err,vmax(weighted(W,z)-V))
            count+=h.size
    print(count,'moving cell cases','max reconstruction error',err,now())
    assert err<5e-14
    ss=1.e14/g.dt
    M=U[...,0]/W[...,0]
    F=full(W)
    for rr,expected in [((0.,0.,ss),M),((.4*ss,.6*ss,ss),.4),
                        ((1.,3.,ss),(M+g.dt*g.H1/W[...,0])/(1+4*g.dt*g.H1/W[...,0]))]:
        V=relax(U,g,*rr)
        e=vmax((V-F*np.asarray(expected)[...,None])/W[...,0:1])
        print('stiff',rr,'max error in U/W0',e)
        assert e<2e-13
    old=None
    for eps0 in [.02,.01,.005,.0025]:
        rr=np.array([.4,.6,1.])*eps0/g.dt
        v=relax(U,g,*rr)
        r=collide(U,g,*rr)
        e=vmax((v-r)/W[...,0:1])
        print('explicit comparison',eps0,'difference',e)
        if old is not None:assert 3.2<old/e<5.
        old=e
    # At rest all four moments agree with fully implicit Euler.
    Wr=np.array([1.,0.,0.,0.])
    g0=SimpleNamespace(dt=1.,H1=np.asarray(1.),W1=Wr)
    Z=weighted(Wr,cap(h,d))
    rates=10.**rng.uniform(-12,14,(3,)+shape)
    er,ab,sc=rates
    expect=vector((Z[...,0]+er)/(1.+er+ab),Z[...,1:]/(1.+er+ab+sc)[...,None])
    print('moving limit and at-rest exact solve',vmax(relax(Z,g0,*rates)-expect))
    assert vmax(relax(Z,g0,*rates)-expect)<1e-14
    print('PASS',now())
if __name__=='__main__':tests()

