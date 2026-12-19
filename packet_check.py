"""Reference-only ray push for pure cap inputs, exact through degree three.
Tests the implemented streaming formula with scalar outgoing contributions.
"""
from transport import *
from verify import strong,grid,now,vmax
from itertools import product

def packet(h,d):
    z=1-h*(1+np.array([-1,1])/np.sqrt(3))
    a=np.cross(d,E[np.argmin(abs(d))])
    a/=np.linalg.norm(a)
    b=np.cross(d,a)
    # Four equispaced azimuths integrate through degree three.
    r=np.stack((a,b,-a,-b))
    return np.concatenate([t*d+np.sqrt(max(1-t*t,0))*r for t in z],axis=0),h/8
def evaluate(P,k,n):
    return P.p0[k]+n@P.p[k]+(0 if P.Q is None else np.sum((n@P.Q[k])*n,axis=-1))
def oracle(g,h,d):
    T=np.zeros(h.shape+(4,));dt=g.dt
    z=(1-.25*g.h*g.h)/(1+.25*g.h*g.h);s=g.h/(1+.25*g.h*g.h)
    margin=1e6;defect=0
    for k in np.ndindex(h.shape):
        n,weight=packet(h[k],d[k])
        l=np.c_[np.ones(8),n]
        loc=k[:3]+(0,)
        own=l@g.W0[loc]
        for i,(A,alpha) in enumerate(g.space):
            for sign in (1,-1):
                adj=list(k);adj[i]=(adj[i]+sign)%h.shape[i];adj=tuple(adj)
                key=loc if sign==1 else adj[:3]+(0,)
                y=dt/(2*g.dx[i])*(alpha[key]+sign*evaluate(A,key,n))
                assert min(y)>-5.e-16
                T[adj]+=weight*(y@l)
                own-=y
        B=evaluate(g.B,loc,n)
        alpha=g.B.bound()[loc]
        j=k[-1]
        for sign in (-1,1):
            key=j+(sign>0)
            y=dt*g.eps[key]**3*(alpha+sign*B)/2
            assert min(y)>-5.e-16
            own-=y/g.weight[j]
            if 0<=j+sign<h.shape[-1]:
                T[k[:3]+(j+sign,)]+=weight*(y@l)/g.weight[j+sign]
            else:  # copied exterior bin contributes an inward packet
                y=dt*g.eps[key]**3*(alpha-sign*B)/2
                T[k]+=weight*(y@l)/g.weight[j]
        identity=np.zeros(8)
        for i,(p,alpha) in enumerate(g.rates):
            for sign in (1,-1):
                nr=z*n+sign*s*np.cross(E[i],n)+(1-z)*n[:,i:i+1]*E[i]
                identity+=sign*evaluate(p,loc,nr)/(2*s)
                y=dt*(alpha[loc]+sign*evaluate(p,loc,n))/(2*s)
                assert min(y)>-5.e-16
                T[k]+=weight*(y@np.c_[np.ones(8),nr])
                own-=y
            a,Q=rotate(i,g.C[i].p,g.C[i].Q)
            identity-=evaluate(Poly(g.B.p0*0,a,Q),loc,n)
        defect=max(defect,vmax(identity))
        margin=min(margin,min(own))
        T[k]+=weight*(own@l)
    assert margin>=0
    return T,margin,defect
if __name__=='__main__':
    print(now())
    X,dx=grid([3,4,3]);eps=np.array([0.,.2,.4,.7,1.3])
    shape=X.shape[:3]+(len(eps)-1,)
    rng=np.random.default_rng(322089)
    h=rng.uniform(size=shape);h.ravel()[0::9]=0.;h.ravel()[1::9]=1.
    d=rng.normal(size=shape+(3,));d/=norm(d)[...,None]
    for angle in (.07,.5,1.):
        g=slab(strong,.055,X,dx,eps,.0017,angle)
        U=weighted(g.W0,cap(h,d))
        F,_=step(U,g)
        V,m,r=oracle(g,h,d)
        print('h',angle,'CFL max',g.cfl.max(),'minimum self coefficient',m,
              'max rotation residual',r,'max output difference',vmax(F-V))
        assert vmax(F-V)<2.e-14 and r<2.e-13
    print('PASS',now())

