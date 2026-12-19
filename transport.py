"""Four Eulerian moments per space-energy cell, arbitrary comoving energy.
No angular grid or quadrature in the solver. All coefficients use a final
tensor index, after arbitrary batch dimensions. See PROOF.md for the scheme.
"""
from dataclasses import dataclass
import numpy as np

E=np.eye(3)
eta=np.diag([-1.,1.,1.,1.])
dot=lambda a,b: np.einsum('...i,...i->...',a,b)
norm=lambda a: np.sqrt(dot(a,a))
mv=lambda a,b: np.einsum('...ij,...j->...i',a,b)
tr=lambda q: np.trace(q,axis1=-2,axis2=-1)
outer=lambda a,b: a[...,None]*b[...,None,:]
transpose=lambda a: a.swapaxes(-1,-2)
sym=lambda x: (x+transpose(x))*.5
def vector(m,j):
    a,b=np.broadcast_arrays(m[...,None],j[...,0:1])
    return np.concatenate((a,np.broadcast_to(j,a.shape[:-1]+(3,))),axis=-1)
def sym3(d):
    return (d[...,None,None]*E+np.einsum('...j,ik->...ijk',d,E)
            +np.einsum('...k,ij->...ijk',d,E))
def cartesian(z):
    x,y,u=np.moveaxis(z,-1,0)
    O=0*x
    return np.stack((O,-u,y,u,O,-x,-y,x,O),-1).reshape(z.shape+(3,))
L=cartesian(E)
def cap(h,d):
    """Pure cap of area fraction h about a unit vector d."""
    q=h*(1-h)
    B=h*h*(1-2/3*h)
    dd=outer(d,d)
    return (h,q[...,None]*d,
            B[...,None,None]*E+(q*(1-2*h))[...,None,None]*dd,
            (q*q)[...,None,None,None]*sym3(d)
            +(q*(1-5*q))[...,None,None,None]*dd[...,None]*d[...,None,None,:])
def affine(c,d):
    return c,d/3,c[...,None,None]*E/3,sym3(d)/15
def weighted(W,u):
    """Contract an affine time coefficient W with moments through order two."""
    w,p=W[...,0],W[...,1:]
    m,j,q=u[:3]
    return vector(w*m+dot(p,j),w[...,None]*j+mv(q,p))
def full(W):
    return vector(W[...,0],W[...,1:]/3)
def scaled_cap(m,v,d,steps=51):
    """Boundary on ray d at given positive m<=1/2. All arrays flattened."""
    a=dot(v,d)
    vp=v-a[:,None]*d
    vp2=dot(vp,vp)
    speed=norm(v)
    lo=np.maximum(1/(1+np.sqrt(1-m)),1/(1+speed))
    hi=np.minimum(1/np.sqrt(m),1/(1-speed))
    def extent(x):
        h=x*m
        b=(1/3)-x*h*(1-2/3*h)
        c=x*h+1-2*h
        q=b/c
        y=np.sqrt(1-q*q*vp2)
        return h,b,c,q,y
    for _ in range(steps):
        x=(lo+hi)*.5
        h,b,c,q,y=extent(x)
        f=x*(h+(1-h)*(1+a*y+q*vp2))-1
        neg=f<0
        lo=np.where(neg,x,lo)
        hi=np.where(neg,hi,x)
    h,b,c,q,y=extent((lo+hi)*.5)
    return h,y[:,None]*d+q[:,None]*vp,c*y-b*a
def reconstruct(U,W,atol=2e-13,dilute=.5):
    """Reconstruct one common bounded occupation through tensor degree three.
    atol is an absolute floating-point acceptance tolerance in U/W0. It
    accommodates input rounding at the boundary. Exact data require none.
    """
    shape=U.shape[:-1]
    w=np.broadcast_to(W,U.shape).reshape(-1,4)
    if np.any(w[:,0]<=norm(w[:,1:])):raise ValueError('time coefficient')
    v=w[:,1:]/w[:,0:1]
    m=U[...,0].ravel()/w[:,0]
    j=U.reshape(-1,4)[:,1:]/w[:,0:1]
    if not (np.isfinite(m).all() and np.isfinite(j).all()):raise ValueError('nonfinite')
    if np.any((m< -atol)|(m>1+atol)):raise ValueError('density')
    vac=m>.5
    m=np.maximum(np.where(vac,1-m,m),0.)
    j=np.where(vac[:,None],v/3-j,j)
    zero=m==0
    if np.any(zero&(norm(j)>atol)):raise ValueError('endpoint')
    j[zero]=0.
    if dilute:
        # Raise the mass while preserving j/m along a feasible ray.
        scaled=np.divide(j,m[:,None],out=np.zeros_like(j),where=(~zero)[:,None])
        if not 0<dilute<=1:raise ValueError("dilution parameter")
        upper=(1-norm(v))*np.minimum(.5,dilute*(1-norm(scaled)))
        surrogate=np.maximum(m,upper)
        factor=np.divide(m,surrogate,out=np.zeros_like(m),where=surrogate>0)
        j=scaled*surrogate[:,None]
        m=surrogate

    c=(m-dot(v,j))/(1-dot(v,v)/3)
    d0=3*j-c[:,None]*v
    nonlinear=norm(d0)>np.minimum(c,1-c)
    if nonlinear.any():
        t=nonlinear
        mt=m[t];vt=v[t]
        diff=j[t]/mt[:,None]-vt/3
        mu=norm(diff)
        d=diff/mu[:,None]
        k=dot(vt,d)/(1-dot(vt,vt)/3)
        z=3*d+k[:,None]*vt
        D=norm(z)
        r=np.minimum(mt/(D+k),(1-mt)/(D-k))
        c[t]=mt-k*r
        d0[t]=z*r[:,None]
        h,axis,rho=scaled_cap(mt,vt,d)
        if not np.all(mt*(mu-rho)<=atol):raise ValueError('flux')
        beta=np.clip((mu-r/mt)/(rho-r/mt),0.,1.)
        moments=affine(c,d0)
        for i,(x,y) in enumerate(zip(moments,cap(h,axis))):
            b=beta.reshape((-1,)+(1,)*i)
            x[t]=(1-b)*x[t]+b*y
    else:moments=affine(c,d0)
    if dilute:
        for i,x in enumerate(moments):
            x*=factor.reshape((-1,)+(1,)*i)
    if vac.any():
        for x,y in zip(moments,(1.,np.zeros(3),E/3,np.zeros((3,3,3)))):
            x[vac]=y-x[vac]
    return tuple(x.reshape(shape+(3,)*i) for i,x in enumerate(moments))


@dataclass
class Poly:
    """p0 + p.n + n.Q.n, with Q symmetric and trace free if present."""
    p0: np.ndarray
    p: np.ndarray
    Q: object=None
    def bound(self):
        z=np.abs(self.p0)+norm(self.p)
        if self.Q is not None:z+=np.sqrt(np.einsum('...ij,...ij->...',self.Q,self.Q))
        return z
    def apply(self,u):
        m,j,q=u[:3]
        x=self.p0*m+dot(self.p,j)
        y=self.p0[...,None]*j+mv(q,self.p)
        if self.Q is not None:
            x+=np.einsum('...ij,...ij->...',self.Q,q)
            y+=np.einsum('...ij,...ijk->...k',self.Q,u[3])
        return vector(x,y)
    def eval(self,n):
        z=self.p0+dot(self.p,n)
        if self.Q is not None:z+=dot(n,mv(self.Q,n))
        return z
def poly(p0,p,Q):
    Q=sym(Q); u=tr(Q)/3
    return Poly(p0+u,p,Q-u[...,None,None]*E)
def coeff(e,j):
    return e[...,j]/np.abs(np.linalg.det(e))[...,None]
def connection(e,de):
    """Frame rows e[a,mu], coordinate derivatives de[nu,b,mu].
    Return b and omega coefficients in the basis (1,n1,n2,n3).
    """
    ei=np.linalg.inv(e)
    gi=transpose(e)@eta@e
    g=ei@eta@transpose(ei)
    dgi=transpose(de)@eta@e[...,None,:,:]
    dg=-g[...,None,:,:]@(dgi+transpose(dgi))@g[...,None,:,:]
    z=np.einsum('...ij,...kjl->...ikl',gi,dg)
    christ=(z+transpose(z)-np.einsum('...ij,...jkl->...ikl',gi,dg))*.5
    d=de+np.einsum('...mnl,...bl->...nbm',christ,e)
    p=np.einsum('...ma,...nbm->...abn',ei,d)
    gamma=np.einsum('...abn,...cn->...abc',p,e)
    b=-(gamma[...,0,1:,:]+gamma[...,1:,0,:])*.5
    j=gamma[...,1:,1:,:]
    omega=(j-j.swapaxes(-3,-2))*.5
    omega=omega[...,[1,2,0],[2,0,1],:]
    return b,omega
def coeff_BC(e,de):
    b,om=connection(e,de)
    H=1/np.abs(np.linalg.det(e))
    b=b*H[...,None,None]
    om=om*H[...,None,None]
    B=poly(H*0,b[...,0],b[...,1:])
    C=[]
    for i in range(3):
        cross=transpose(L[i])@b
        C.append(poly(om[...,i,0],om[...,i,1:]+cross[...,0],cross[...,1:]))
    return B,C
def rotate(i,p,Q):
    """T_i applied to linear and symmetric quadratic coefficients."""
    return mv(L[i].T,p),L[i].T@Q+Q@L[i]
def residual(D,B,C):
    p=D[...,1:]+3*B.p
    Q=3*B.Q
    for i,w in enumerate(C):
        u,v=rotate(i,w.p,w.Q)
        p+=u;Q+=v
    return Poly(D[...,0]+3*B.p0,p,Q)
def geometry_correction(D,B,C):
    R=residual(D,B,C)
    A=[]
    for i,x in enumerate(C):
        y,Z=rotate(i,R.p/2,R.Q/6)
        A.append(Poly(x.p0,x.p+y,x.Q+Z))
    return Poly(-D[...,0]/3,B.p,B.Q),A
def jump(C,h):
    if not 0<h<=1:raise ValueError('rotation scale')
    z=(1-h*h/4)/(1+h*h/4)
    rates=[]
    for i,p in enumerate(C):
        Q=p.Q
        P=E-outer(E[i],E[i])
        Q2=P@Q@P
        Q2-=tr(Q2)[...,None,None]*P*.5
        x=Poly(p.p0,p.p,Q+(1/z-1)*Q2)
        rates.append((x,x.bound()))
    return rates
def angular(u,rates,h):
    """First-moment part of L* acting on reconstructed moments."""
    j=u[1]
    y=np.zeros_like(j)
    for i,(P,a) in enumerate(rates):
        g=P.apply(u)[...,1:]
        y+=mv(L[i],g)-h*.5*a[...,None]*(j-j[...,i:i+1]*E[i])
    return y


@dataclass
class Slab:
    W0: np.ndarray
    W1: np.ndarray
    H1: np.ndarray
    dx: np.ndarray
    eps: np.ndarray
    dt: float
    h: float
    space: list
    B: Poly
    C: list
    rates: list
    cfl: np.ndarray
    raw: Poly
    corrected: Poly
    @property
    def weight(self):return np.diff(self.eps**3)/3
def slab(frame,t,x,dx,eps,dt,h):
    """Periodic 3D space, energy faces eps, centered connections.
    x contains cell centers with shape (nx,ny,nz,3).
    """
    assert x.ndim==4 and x.shape[-1]==3
    dx=np.array(dx)
    eps=np.array(eps)
    if eps[0]<0 or np.any(np.diff(eps)<=0):raise ValueError('energy mesh')
    x=x[...,None,:]
    e0=frame(t,x);e1=frame(t+dt,x)
    W0=coeff(e0,0);W1=coeff(e1,0)
    H1=1/np.abs(np.linalg.det(e1))
    t+=dt/2
    e=frame(t,x)
    D=(W1-W0)/dt
    deriv=[(e1-e0)/dt]
    space=[]
    limit=0.
    for i,step in enumerate(dx):
        eu=frame(t,x+.5*step*E[i])
        el=np.roll(eu,1,axis=i)
        deriv.append((eu-el)/step)
        z=coeff(eu,i+1)
        p=Poly(z[...,0],z[...,1:])
        a=p.bound()
        space.append((p,a))
        D+=(z-np.roll(z,1,axis=i))/step
        limit=limit+(a+np.roll(a,1,axis=i))/step
    B,C=coeff_BC(e,np.stack(deriv,-3))
    raw=residual(D,B,C)
    B,C=geometry_correction(D,B,C)
    corrected=residual(D,B,C)
    rates=jump(C,h)
    limit+=sum(a for _,a in rates)*(1+h*h/4)/h
    ec=eps**3
    limit=limit+B.bound()*(ec[1:]+ec[:-1])*3/np.diff(ec)
    cfl=dt*limit/(W0[...,0]-norm(W0[...,1:]))
    return Slab(W0,W1,H1,dx,eps,dt,h,space,B,C,rates,cfl,raw,corrected)
def plusminus(P,a,u):
    F=P.apply(u);G=a[...,None]*vector(*u[:2])
    return (F+G)/2,(F-G)/2
def step(U,g,lo=None,hi=None):
    """One update. lo,hi are optional exterior angular moment tuples
    containing the singleton energy dimension. Default copies adjacent bin.
    Returns the new U and oriented energy boundary count per spatial cell.
    """
    if not np.all(g.cfl<=1):raise ValueError('transport CFL')
    u=reconstruct(U,g.W0)
    out=U.copy()
    for i,(P,a) in enumerate(g.space):
        right=tuple(np.roll(x,-1,axis=i) for x in u[:3])
        F=.5*(P.apply(u)+P.apply(right)+a[...,None]*(vector(*u[:2])-vector(*right[:2])))
        out-=g.dt/g.dx[i]*(F-np.roll(F,1,axis=i))
    a=g.B.bound()
    pos,neg=plusminus(g.B,a,u)
    left=pos[...,:1,:] if lo is None else plusminus(g.B,a,lo)[0]
    right=neg[...,-1:,:] if hi is None else plusminus(g.B,a,hi)[1]
    F=np.concatenate((left,pos),axis=-2)+np.concatenate((neg,right),axis=-2)
    F*=g.eps[:,None]**3
    out-=g.dt*np.diff(F,axis=-2)/g.weight[:,None]
    out[...,1:]+=g.dt*angular(u,g.rates,g.h)
    return out,g.dt*(F[...,-1,0]-F[...,0,0])
def collide(U,g,em,ab,sc,substeps=1):
    """Explicit isotropic collision step after streaming, same geometry."""
    em,ab,sc=np.broadcast_arrays(em,ab,sc)
    if not all(np.all(x>=0) for x in (em,ab,sc)):raise ValueError('rate')
    a=g.dt*g.H1/substeps
    if not np.all(a*(em+ab+sc)<=g.W1[...,0]-norm(g.W1[...,1:])):
        raise ValueError('collision CFL')
    for _ in range(substeps):
        m,j,*_=reconstruct(U,g.W1)
        U=U+vector(a*(em*(1-m)-ab*m),-(a*(em+ab+sc))[...,None]*j)
    return U


def relax(U,g,em,ab,sc):
    """One positive, number-conservative (elastic) homogeneous relaxation.
    No collision CFL or scalar iteration. See PROOF.md section 10.
    """
    em,ab,sc=np.broadcast_arrays(em,ab,sc)
    if not all(np.all(x>=0) for x in (em,ab,sc)):raise ValueError('rate')
    w0=g.W1[...,0]
    v=g.W1[...,1:]/w0[...,None]
    w=1-norm(v)
    b=em+ab
    r=b+sc
    alpha=g.dt*g.H1/w0
    a=alpha*b
    u=alpha*r
    q=u/(1+u);qc=1/(1+u)
    k=u/(w+u);kc=w/(w+u)
    J,F,*_=reconstruct(U,g.W1)
    m=U[...,0]/w0
    j=U[...,1:]/w0[...,None]
    mean=kc*J+k*m
    equilibrium=np.divide(em,b,where=b>0,out=np.zeros_like(b,dtype=float))
    loss=np.divide(sc,r,where=r>0,out=np.zeros_like(r,dtype=float))/(1+a)
    T=(1-loss)*equilibrium+loss*mean
    absorb=a/(1+a)
    # Equivalent to m + absorb*(equilibrium - mean), arranged for high opacity.
    mnew=(m/(1+a)+absorb*(equilibrium+kc*(m-J)))
    jnew=qc[...,None]*j+(q*kc)[...,None]*(j-F)+(q*k*T/3)[...,None]*v
    # Preserve exact floating-point number under pure scattering.
    return vector(np.where(b==0,U[...,0],w0*mnew),
                  np.where((r==0)[...,None],U[...,1:],w0[...,None]*jnew))

