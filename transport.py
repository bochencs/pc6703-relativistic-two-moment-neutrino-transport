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


# --- Weighted Fermi-Dirac Maximum-Entropy (M1-FD) closure (zero angular grid/quadrature) ---
def _cvz_weights(n=24):
    """Cohen-Villegas-Zagier alternating-series weights for -Li_s(-u), u in [0, 1]."""
    d=(3.+np.sqrt(8.))**n
    d=.5*(d+1./d)
    b=-1.; c=-d
    w=np.empty(n,dtype=float)
    for k in range(n):
        c=b-c
        w[k]=c/d
        b=(k+n)*(k-n)*b/((k+.5)*(k+1.))
    return w

def _logistic_poly_matrix(M=36):
    """Coefficients of P_m(f) = f^{(m)}/m! in powers of f for small-r Taylor expansion."""
    polys=[np.array([0.,1.])]
    for m in range(M):
        p=polys[-1]
        dp=p[1:]*np.arange(1,len(p))
        nxt=np.zeros(len(dp)+2)
        nxt[1:-1]+=dp; nxt[2:]-=dp
        polys.append(nxt/(m+1))
    mat=np.zeros((M+1,M+2))
    for m,p in enumerate(polys):
        mat[m,:len(p)]=p
    return mat

_CVZ_N=24
_CVZ_WS=_cvz_weights(_CVZ_N)
_CVZ_K=np.arange(1,_CVZ_N+1,dtype=float)
_CVZ_C234=np.stack((_CVZ_WS/(_CVZ_K**2),_CVZ_WS/(_CVZ_K**3),_CVZ_WS/(_CVZ_K**4)),axis=0)
_LOG_M=36
_LOG_MAT=_logistic_poly_matrix(_LOG_M)

def _sigmoid(x):
    e=np.exp(-np.minimum(np.abs(x),745.))
    return np.where(x>=0.,1./(1.+e),e/(1.+e))

def _softplus(x):
    e=np.exp(-np.minimum(np.abs(x),745.))
    return np.maximum(x,0.)+np.log1p(e)

def _li_neg_1to4(u):
    """Evaluate -Li_s(-u) for s=1,2,3,4 and u in [0, 1] without quadrature."""
    u=np.asarray(u,dtype=float)
    shape=u.shape
    uf=u.ravel()
    # Vandermonde powers u^1..u^N built via doubling/cumprod + single BLAS matmul
    p=np.empty((_CVZ_N,uf.size),dtype=float)
    p[0]=uf
    for idx in range(1,_CVZ_N):
        p[idx]=p[idx-1]*uf
    out=np.empty((4,uf.size),dtype=float)
    out[0]=np.log1p(uf)
    out[1:]=_CVZ_C234@p
    return out.reshape((4,)+shape)

def fd_moments_1d(alpha0,r):
    """Closed-form axial moments I_0..I_3 and Hessian moments J_0..J_3 of
    f(z) = 1 / (1 + exp(-alpha0 - r*z)) on [-1, 1] with weight dz/2, r >= 0.
    Uses logistic Taylor series (r <= 1) and exact polylogarithms Li_{1..4} (r > 1).
    """
    alpha0=np.asarray(alpha0,dtype=float)
    r=np.asarray(r,dtype=float)
    shape=np.broadcast_shapes(alpha0.shape,r.shape)
    a0=np.broadcast_to(alpha0,shape).ravel()
    rv=np.broadcast_to(r,shape).ravel()
    n=a0.size
    I=np.empty((4,n),dtype=float)
    J=np.empty((4,n),dtype=float)

    flip=a0>0.
    a=np.where(flip,-a0,a0)
    reg_small=rv<=1.
    reg_dilute=(~reg_small)&(a+rv<=0.)
    reg_cap=(~reg_small)&(~reg_dilute)

    if np.any(reg_small):
        as_=a[reg_small]; rs_=rv[reg_small]
        f0=_sigmoid(as_)
        fp=np.ones((_LOG_M+2,as_.size))
        for p in range(1,_LOG_M+2): fp[p]=fp[p-1]*f0
        cm=_LOG_MAT@fp
        rp=np.ones((_LOG_M+1,as_.size))
        for m in range(1,_LOG_M+1): rp[m]=rp[m-1]*rs_
        cr=cm*rp
        for k in range(4):
            ms=np.arange(k%2,_LOG_M+1,2)
            I[k,reg_small]=np.sum(cr[ms]/(ms+k+1)[:,None],axis=0)
            msj=np.arange(k%2,_LOG_M,2)
            J[k,reg_small]=np.sum(((msj+1)[:,None]*cm[msj+1]*rp[msj])/(msj+k+1)[:,None],axis=0)

    if np.any(reg_dilute):
        ad=a[reg_dilute]; rd=rv[reg_dilute]
        up=np.exp(np.maximum(ad+rd,-745.))
        um=np.exp(np.maximum(ad-rd,-745.))
        Sp=_li_neg_1to4(up); Sm=_li_neg_1to4(um)
        invr=1./rd; invr2=invr*invr; invr3=invr2*invr; invr4=invr2*invr2
        I0=.5*invr*(Sp[0]-Sm[0])
        I1=.5*invr*(Sp[0]+Sm[0])-.5*invr2*(Sp[1]-Sm[1])
        I2=.5*invr*(Sp[0]-Sm[0])-invr2*(Sp[1]+Sm[1])+invr3*(Sp[2]-Sm[2])
        I3=.5*invr*(Sp[0]+Sm[0])-1.5*invr2*(Sp[1]-Sm[1])+3.*invr3*(Sp[2]+Sm[2])-3.*invr4*(Sp[3]-Sm[3])
        I[0,reg_dilute]=I0; I[1,reg_dilute]=I1; I[2,reg_dilute]=I2; I[3,reg_dilute]=I3
        gp=up/(1.+up); gm=um/(1.+um)
        J[0,reg_dilute]=.5*invr*(gp-gm)
        J[1,reg_dilute]=.5*invr*(gp+gm)-invr*I0
        J[2,reg_dilute]=.5*invr*(gp-gm)-2.*invr*I1
        J[3,reg_dilute]=.5*invr*(gp+gm)-3.*invr*I2

    if np.any(reg_cap):
        ac=a[reg_cap]; rc=rv[reg_cap]
        x0=-ac/rc; h=.5*(1.-x0)
        I0c=h; I1c=h*(1.-h)
        I2c=h*(1.-2.*h+(4./3.)*h*h)
        I3c=h*(1.-3.*h+4.*h*h-2.*h*h*h)
        S2_1=np.pi**2/12.; S4_1=7.*np.pi**4/720.
        A=rc-ac; B=rc+ac
        invr=1./rc; invr2=invr*invr; invr3=invr2*invr
        uA=np.exp(-np.minimum(A,745.)); uB=np.exp(-np.minimum(B,745.))
        SA=_li_neg_1to4(uA); SB=_li_neg_1to4(uB)
        lnA=SA[0]; lnB=SB[0]
        D0=lnB-lnA
        S1sum=2.*S2_1-SA[1]-SB[1]-A*lnA-B*lnB
        D2=2.*(SB[2]-SA[2])+B*(2.*SB[1]+B*lnB)-A*(2.*SA[1]+A*lnA)
        S3sum=12.*S4_1-6.*(SA[3]+SB[3])-A*(6.*SA[2]+A*(3.*SA[1]+A*lnA))-B*(6.*SB[2]+B*(3.*SB[1]+B*lnB))
        I0=I0c+.5*invr*D0
        I1=I1c+.5*invr*(x0*D0-invr*S1sum)
        I2=I2c+.5*invr*(x0*x0*D0-2.*x0*invr*S1sum+invr2*D2)
        I3=I3c+.5*invr*(x0**3*D0-3.*x0*x0*invr*S1sum+3.*x0*invr2*D2-invr3*S3sum)
        I[0,reg_cap]=I0; I[1,reg_cap]=I1; I[2,reg_cap]=I2; I[3,reg_cap]=I3
        gp=_sigmoid(ac+rc); gm=_sigmoid(ac-rc)
        J[0,reg_cap]=.5*invr*(gp-gm)
        J[1,reg_cap]=.5*invr*(gp+gm)-invr*I0
        J[2,reg_cap]=.5*invr*(gp-gm)-2.*invr*I1
        J[3,reg_cap]=.5*invr*(gp+gm)-3.*invr*I2

    if np.any(flip):
        I[0,flip]=1.-I[0,flip]
        I[2,flip]=(1./3.)-I[2,flip]
        J[1,flip]=-J[1,flip]
        J[3,flip]=-J[3,flip]

    return tuple(I[k].reshape(shape) for k in range(4)), tuple(J[k].reshape(shape) for k in range(4))

def fd_tensors(alpha):
    """Unweighted angular moments (M0..M3) and Hessian moments (H0..H3) for
    f_alpha(n) = 1 / (1 + exp(-alpha_0 - alpha_vec.n)).
    """
    alpha=np.asarray(alpha,dtype=float)
    a0=alpha[...,0]; av=alpha[...,1:]
    r=norm(av)
    safe_r=np.where(r>0.,r,1.)
    e=np.where((r>0.)[...,None],av/safe_r[...,None],np.array([0.,0.,1.]))
    (I0,I1,I2,I3),(J0,J1,J2,J3)=fd_moments_1d(a0,r)
    ee=outer(e,e)
    P2=.5*(I0-I2); Q2=.5*(3.*I2-I0)
    P3=.5*(I1-I3); Q3=.5*(5.*I3-3.*I1)
    M=(I0,I1[...,None]*e,
       P2[...,None,None]*E+Q2[...,None,None]*ee,
       P3[...,None,None,None]*sym3(e)+Q3[...,None,None,None]*ee[...,None]*e[...,None,None,:])
    JP2=.5*(J0-J2); JQ2=.5*(3.*J2-J0)
    JP3=.5*(J1-J3); JQ3=.5*(5.*J3-3.*J1)
    H=(J0,J1[...,None]*e,
       JP2[...,None,None]*E+JQ2[...,None,None]*ee,
       JP3[...,None,None,None]*sym3(e)+JQ3[...,None,None,None]*ee[...,None]*e[...,None,None,:])
    return M,H,(I0,I1,I2,I3),r

def _fd_dual_potential(alpha,v,m_tgt,j_tgt,I_tup,r):
    a0=alpha[...,0]; av=alpha[...,1:]
    I0,I1,I2,_=I_tup
    K0=.5*(_softplus(a0+r)+_softplus(a0-r))-r*I1
    return K0+.5*dot(v,av)*(I0-I2)-m_tgt*a0-dot(j_tgt,av)

def _fd_eval_grad_hess(alpha,v):
    M,H,I_tup,r=fd_tensors(alpha)
    M0,M1,M2,_=M; H0,H1,H2,H3=H
    m=M0+dot(v,M1)
    j=M1+mv(M2,v)
    n=alpha.shape[0]
    G=np.empty((n,4,4),dtype=float)
    G[:,0,0]=H0+dot(v,H1)
    g01=H1+mv(H2,v)
    G[:,0,1:]=g01; G[:,1:,0]=g01
    G[:,1:,1:]=H2+np.einsum('...ijk,...k->...ij',H3,v)
    return m,j,G,M,I_tup,r

def _fd_eval_res_only(alpha,v,m_tgt,j_tgt):
    a0=alpha[:,0]; av=alpha[:,1:]
    r=norm(av)
    safe_r=np.where(r>0.,r,1.)
    e=np.where((r>0.)[:,None],av/safe_r[:,None],np.array([0.,0.,1.]))
    I_tup,_=fd_moments_1d(a0,r)
    I0,I1,I2,_=I_tup
    P2=.5*(I0-I2); Q2=.5*(3.*I2-I0)
    ve=dot(v,e)
    m=I0+I1*ve
    j=(I1+Q2*ve)[:,None]*e+P2[:,None]*v
    err=np.maximum(np.abs(m-m_tgt),np.max(np.abs(j-j_tgt),axis=-1))
    psi=_fd_dual_potential(alpha,v,m_tgt,j_tgt,I_tup,r)
    return psi,err

def reconstruct_maxent(U,W,atol=2e-13,return_alpha=False):
    """Weighted Fermi-Dirac maximum-entropy (M1-FD) closure.
    Maximizes -<W(n)(f ln f + (1-f) ln(1-f))> subject to <W(n) l f> = U.
    Globally symmetric hyperbolic with real characteristic coordinate speeds
    within [min_n(A^s/W), max_n(A^s/W)] (and [-1, 1] in a physical orthonormal
    frame) on the entire interior of the Pauli moment domain, converging
    continuously to the exact weighted cap on the boundary. Zero angular grid/quadrature.
    """
    shape=U.shape[:-1]
    w=np.broadcast_to(W,U.shape).reshape(-1,4)
    if np.any(w[:,0]<=norm(w[:,1:])):raise ValueError('time coefficient')
    v=w[:,1:]/w[:,0:1]
    m=U[...,0].ravel()/w[:,0]
    j=U.reshape(-1,4)[:,1:]/w[:,0:1]
    if not (np.isfinite(m).all() and np.isfinite(j).all()):raise ValueError('nonfinite')
    if np.any((m<-atol)|(m>1.+atol)):raise ValueError('density')
    N=m.size

    vac=m>.5
    m_w=np.maximum(np.where(vac,1.-m,m),0.)
    j_w=np.where(vac[:,None],v/3.-j,j)
    zero=m_w==0.
    if np.any(zero&(norm(j_w)>atol)):raise ValueError('endpoint')
    j_w[zero]=0.

    M0=np.zeros(N); M1=np.zeros((N,3)); M2=np.zeros((N,3,3)); M3=np.zeros((N,3,3,3))
    alpha_out=np.zeros((N,4))
    alpha_out[zero,0]=-np.inf

    nz=~zero
    if np.any(nz):
        mn=m_w[nz]; jn=j_w[nz]; vn=v[nz]
        diff=jn/mn[:,None]-vn/3.
        mu=norm(diff)
        iso=mu==0.
        nz_idx=np.flatnonzero(nz)
        if np.any(iso):
            ii=nz_idx[iso]; mi=mn[iso]
            M0[ii]=mi; M2[ii]=(mi/3.)[:,None,None]*E
            alpha_out[ii,0]=np.log(mi/(1.-mi))

        aniso=~iso
        if np.any(aniso):
            ia=nz_idx[aniso]
            ma=mn[aniso]; ja=jn[aniso]; va=vn[aniso]; mua=mu[aniso]
            da=diff[aniso]/mua[:,None]
            h_cap,axis_cap,rho_cap=scaled_cap(ma,va,da)
            gap=ma*(rho_cap-mua)
            if not np.all(gap>=-atol):raise ValueError('flux')
            on_bdry=gap<=1e-14*ma
            if np.any(on_bdry):
                ib=ia[on_bdry]
                M0[ib],M1[ib],M2[ib],M3[ib]=cap(h_cap[on_bdry],axis_cap[on_bdry])
                alpha_out[ib,0]=-np.inf

            interior=~on_bdry
            if np.any(interior):
                ii=ia[interior]
                mi=ma[interior]; ji=ja[interior]; vi=va[interior]
                mui=mua[interior]; rhoi=rho_cap[interior]
                hi=h_cap[interior]; axisi=axis_cap[interior]
                beta=np.clip(mui/rhoi,0.,1.-1e-15)
                one_mb=np.maximum(1.-beta,1e-15)

                r_som=np.pi/np.sqrt(6.*np.maximum(hi*(1.-hi),1e-30)*one_mb)
                r0=np.where(beta>.85,np.minimum(r_som,1e5),2.5*beta/one_mb)
                a0_iso=np.log(np.maximum(mi,1e-300)/np.maximum(1.-mi,1e-300))
                a0_cap=-r0*(1.-2.*hi)
                w_b=beta*beta
                a0_init=(1.-w_b)*a0_iso+w_b*a0_cap
                dil=(mi<1e-2)&(beta<.85)&(a0_init>a0_iso)
                a0_init=np.where(
                    dil,
                    a0_iso-r0+np.log(np.maximum(2.*r0/(1.-np.exp(-2.*np.maximum(r0,1e-8))),1.)),
                    a0_init)
                alp=np.concatenate((a0_init[:,None],r0[:,None]*axisi),axis=-1)

                act=np.arange(ii.size)
                tol_abs=np.maximum(1e-14*mi,1e-300)
                for _ in range(70):
                    if act.size==0:break
                    a_c=alp[act]; v_c=vi[act]; m_c=mi[act]; j_c=ji[act]
                    mc,jc,Gc,Mc,Ic,rc=_fd_eval_grad_hess(a_c,v_c)
                    grad=np.concatenate(((mc-m_c)[:,None],jc-j_c),axis=-1)
                    err=np.max(np.abs(grad),axis=-1)
                    done=err<=tol_abs[act]
                    if np.any(done):
                        id_done=ii[act[done]]
                        M0[id_done]=Mc[0][done]; M1[id_done]=Mc[1][done]
                        M2[id_done]=Mc[2][done]; M3[id_done]=Mc[3][done]
                        alpha_out[id_done]=a_c[done]
                        act=act[~done]
                        if act.size==0:break
                        a_c=a_c[~done]; v_c=v_c[~done]; m_c=m_c[~done]; j_c=j_c[~done]
                        Gc=Gc[~done]; grad=grad[~done]; err=err[~done]
                        Ic=tuple(x[~done] for x in Ic); rc=rc[~done]

                    Gc=.5*(Gc+Gc.swapaxes(-1,-2))
                    try:
                        step=-np.linalg.solve(Gc,grad[...,None])[...,0]
                    except np.linalg.LinAlgError:
                        diag=np.maximum(np.diagonal(Gc,axis1=-2,axis2=-1),1e-300)
                        Gc_reg=Gc+(1e-10*diag)[...,None]*np.eye(4)
                        step=-np.linalg.solve(Gc_reg,grad[...,None])[...,0]

                    anorm=np.linalg.norm(a_c,axis=-1)
                    snorm=np.linalg.norm(step,axis=-1)
                    max_step=np.maximum(10.,2.*(1.+anorm))
                    step=step*np.minimum(1.,max_step/np.maximum(snorm,1e-300))[:,None]

                    psi0=_fd_dual_potential(a_c,v_c,m_c,j_c,Ic,rc)
                    slope=dot(grad,step)
                    bad_dir=(~np.isfinite(slope))|(slope>=0.)
                    if np.any(bad_dir):
                        diag=np.maximum(np.diagonal(Gc[bad_dir],axis1=-2,axis2=-1),1e-300)
                        Gc_reg=Gc[bad_dir]+(1e-6*diag)[...,None]*np.eye(4)
                        step_lm=-np.linalg.solve(Gc_reg,grad[bad_dir,...,None])[...,0]
                        sl_lm=dot(grad[bad_dir],step_lm)
                        still_bad=(~np.isfinite(sl_lm))|(sl_lm>=0.)
                        if np.any(still_bad):
                            gn=np.maximum(np.linalg.norm(grad[bad_dir][still_bad],axis=-1,keepdims=True),1e-300)
                            step_lm[still_bad]=-grad[bad_dir][still_bad]/gn
                            sl_lm[still_bad]=dot(grad[bad_dir][still_bad],step_lm[still_bad])
                        step[bad_dir]=step_lm
                        slope[bad_dir]=sl_lm

                    t_step=np.ones(act.size)
                    a_new=a_c+step
                    for _ in range(22):
                        psi_try,err_try=_fd_eval_res_only(a_new,v_c,m_c,j_c)
                        ok=np.isfinite(psi_try)&((err_try<.75*err)|(psi_try<=psi0+1e-4*t_step*slope))
                        if np.all(ok):break
                        t_step=np.where(ok,t_step,.5*t_step)
                        a_new=a_c+t_step[:,None]*step
                    alp[act]=a_new

                if act.size>0:
                    mc,jc,_,Mc,_,_=_fd_eval_grad_hess(alp[act],vi[act])
                    err=np.max(np.abs(np.concatenate(((mc-mi[act])[:,None],jc-ji[act]),axis=-1)),axis=-1)
                    # Near the extreme cap limit (r >> 1e6), verify whether the exact cap is already within tolerance
                    cb=cap(hi[act],axisi[act])
                    m_cap=cb[0]+dot(vi[act],cb[1])
                    j_cap=cb[1]+mv(cb[2],vi[act])
                    err_cap=np.max(np.abs(np.concatenate(((m_cap-mi[act])[:,None],j_cap-ji[act]),axis=-1)),axis=-1)
                    use_cap=err_cap<err
                    final_err=np.where(use_cap,err_cap,err)
                    if np.any(final_err>np.maximum(atol,1e-12*mi[act])):
                        raise ValueError('maxent convergence')
                    id_rem=ii[act]
                    for k,arr_out in enumerate((M0,M1,M2,M3)):
                        mask=use_cap.reshape((-1,)+(1,)*k)
                        arr_out[id_rem]=np.where(mask,cb[k],Mc[k])
                    alpha_out[id_rem]=np.where(use_cap[:,None],np.array([-np.inf,0.,0.,0.]),alp[act])

    if np.any(vac):
        M0[vac]=1.-M0[vac]; M1[vac]=-M1[vac]
        M2[vac]=E/3.-M2[vac]; M3[vac]=-M3[vac]
        alpha_out[vac]=-alpha_out[vac]

    moments=tuple(x.reshape(shape+(3,)*i) for i,x in enumerate((M0,M1,M2,M3)))
    return (moments,alpha_out.reshape(shape+(4,))) if return_alpha else moments

def maxent_jacobians(alpha,W,A_dir):
    """Exact symmetric Hessian G_U = D_alpha U (SPD), symmetric flux Jacobian
    G_F = D_alpha (A_dir . F), unweighted Jacobian G_1 = D_alpha (J, F), and
    characteristic matrix J_U = G_F @ G_U^{-1} for the M1-FD closure.
    """
    alpha=np.asarray(alpha,dtype=float)
    W=np.asarray(W,dtype=float); A_dir=np.asarray(A_dir,dtype=float)
    _,H,_,_=fd_tensors(alpha)
    H0,H1,H2,H3=H
    def _contract(C):
        c0=C[...,0]; cv=C[...,1:]
        G=np.empty(alpha.shape[:-1]+(4,4),dtype=float)
        G[...,0,0]=c0*H0+dot(cv,H1)
        g01=c0[...,None]*H1+mv(H2,cv)
        G[...,0,1:]=g01; G[...,1:,0]=g01
        G[...,1:,1:]=c0[...,None,None]*H2+np.einsum('...ijk,...k->...ij',H3,cv)
        return G
    G_U=_contract(W)
    G_F=_contract(A_dir)
    G_1=np.empty(alpha.shape[:-1]+(4,4),dtype=float)
    G_1[...,0,0]=H0; G_1[...,0,1:]=H1; G_1[...,1:,0]=H1; G_1[...,1:,1:]=H2
    J_U=G_F@np.linalg.inv(G_U)
    return G_U,G_F,G_1,J_U

def reconstruct_affine_cap(U,W,atol=2e-13,dilute=.5):
    """Legacy affine/cap interpolation closure (retained for comparison only;
    loses hyperbolicity at interior boosted non-affine states — see PROOF.md §2.3).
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

def reconstruct(U,W,atol=2e-13,dilute=.5,closure='maxent'):
    """Reconstruct one common bounded occupation through tensor degree three.
    Default closure='maxent' uses the globally symmetric hyperbolic weighted
    Fermi-Dirac maximum-entropy (M1-FD) closure (no angular grid/quadrature).
    Legacy closure='affine_cap' reproduces the original affine/cap interpolation.
    """
    if closure=='maxent':
        return reconstruct_maxent(U,W,atol=atol)
    if closure=='affine_cap':
        return reconstruct_affine_cap(U,W,atol=atol,dilute=dilute)
    raise ValueError(f'unknown closure: {closure}')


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
def step(U,g,lo=None,hi=None,closure='maxent',dilute=.5):
    """One update. lo,hi are optional exterior angular moment tuples
    containing the singleton energy dimension. Default copies adjacent bin.
    Returns the new U and oriented energy boundary count per spatial cell.
    """
    if not np.all(g.cfl<=1):raise ValueError('transport CFL')
    u=reconstruct(U,g.W0,closure=closure,dilute=dilute)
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
def collide(U,g,em,ab,sc,substeps=1,closure='maxent',dilute=.5):
    """Explicit isotropic collision step after streaming, same geometry."""
    em,ab,sc=np.broadcast_arrays(em,ab,sc)
    if not all(np.all(x>=0) for x in (em,ab,sc)):raise ValueError('rate')
    a=g.dt*g.H1/substeps
    if not np.all(a*(em+ab+sc)<=g.W1[...,0]-norm(g.W1[...,1:])):
        raise ValueError('collision CFL')
    for _ in range(substeps):
        m,j,*_=reconstruct(U,g.W1,closure=closure,dilute=dilute)
        U=U+vector(a*(em*(1-m)-ab*m),-(a*(em+ab+sc))[...,None]*j)
    return U


def relax(U,g,em,ab,sc,closure='maxent',dilute=.5):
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
    J,F,*_=reconstruct(U,g.W1,closure=closure,dilute=dilute)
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

