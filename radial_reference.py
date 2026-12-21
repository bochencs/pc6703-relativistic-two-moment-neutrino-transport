"""Independent axial closure check and continuous antiderivative of the stellar interpolant.

With --derive, require the four archive inputs in snapshots and write the derived
reference table only if it is absent. With --raw, compare to the derived table.
With no flags, only the four angular integrals per radius and boost are needed.
"""
from decimal import Decimal as D,localcontext
import sys
import hashlib
from pathlib import Path
import numpy as np
from transport import reconstruct

here=Path(__file__).resolve().parent
table=here/'radial_moments.csv'
def from_archive():
    paths={}
    for line in (here/'download.log').read_text().splitlines():
        fields=line.split()
        if len(fields)!=2 or len(fields[0])!=64:continue
        path=here/'snapshots'/fields[1]
        assert hashlib.sha256(path.read_bytes()).hexdigest()==fields[0]
        paths[path.name.split('_352ms')[0]]=path
    assert len(paths)==4
    F=np.longdouble
    def data(key,start=3):return np.loadtxt(paths[key],dtype=F,skiprows=start)
    V=data('velocity').ravel()/F('29979245800')
    R=data('radial_grid_centers').ravel()/F(100000)
    E=data('energy_bin_boundaries').ravel()
    A=data('angular_quantities_nue',4).reshape((-1,784,6))
    assert len(R)==len(V)==len(A)==372 and E[0]==0 and E[-1]==380 and len(E)==22
    factor=12*np.arccos(F(-1))**2*(F('1.973269804e-11')/E[-1])**3
    out=[]
    for r,v,z in zip(R,V,A):
        # Stable grouping by sorted printed mu. No interpolation routine or quadrature.
        order=np.argsort(z[:,1],kind='stable')
        mu=z[order,1];x=z[order,5]
        indices=np.r_[0,np.flatnonzero(np.diff(mu)!=0)+1]
        knots=mu[indices]
        avg=np.add.reduceat(x,indices)*factor/np.diff(np.r_[indices,len(mu)])
        assert np.max(abs(knots))<=1 and np.max(avg)<=1 and np.min(avg)>=0
        a=np.r_[F(-1),knots];b=np.r_[knots,F(1)]
        lo=np.r_[avg[0],avg];hi=np.r_[avg,avg[-1]]
        # On a segment use mu=(1-t)a+t b, brightness=(1-t)lo+t hi.
        # Beta integration cancels the binomial coefficients, including endpoints.
        vals=[]
        for k in range(4):
            acc=np.zeros_like(a)
            for j in range(k+1):
                acc+=a**(k-j)*b**j*((k-j+1)*lo+(j+1)*hi)
            vals.append(np.sum((b-a)*acc)/(2*(k+1)*(k+2)))
        out.append([r,v,*vals])
    return np.array(out,dtype=float)
def axial(arg,lam):
    # Independent radial reconstruction. Work in scalars, directly clipping the
    # affine slope to the two endpoint constraints and solving a quadratic cap mass.
    v,J,H,K,L=map(D,map(str,arg))
    m=J+v*H
    assert 0<m<D('.5')
    z=(H+v*K)/m
    M=max(m,(1-abs(v))*min(D('.5'),lam*(1-abs(z))))
    d=(3*M*z-v*M)/(1-v*v/3)
    if d<0:
        sign=-1
    else:
        sign=1
    limit=min(M/(1+sign*v/3),(1-M)/(1-sign*v/3))
    slope=sign*min(abs(d),limit)
    intercept=M-slope*v/3
    aff=[intercept,slope/3,intercept/3,slope/5]
    if abs(d)<=limit:return [float(x*m/M) for x in aff]
    u=sign*v
    area=2*M/(1+u+((1+u)**2-4*u*M).sqrt())
    cap=[D(sign**k)*(1-(1-2*area)**(k+1))/(2*(k+1)) for k in range(4)]
    lo=aff[1]+v*aff[2]
    hi=cap[1]+v*cap[2]
    weight=(M*z-lo)/(hi-lo)
    assert 0<=weight<=1
    return [float((x+weight*(y-x))*m/M) for x,y in zip(aff,cap)]
def main():
    if '--derive' in sys.argv:
        assert not table.exists()
        np.savetxt(table,from_archive(),fmt='%.17g',delimiter=',',header='radius_km,beta,J,F,K,L')
    arr=np.loadtxt(table,delimiter=',')
    assert arr.shape==(372,6)
    r,v,J,H,K,L=arr.T
    if '--raw' in sys.argv:
        raw=from_archive()
        dif=np.max(np.abs((arr[:,2:]-raw[:,2:])/J[:,None]))
        assert np.allclose(arr[:,:2],raw[:,:2],rtol=1e-14,atol=0) and dif<1e-13
        print("archive antiderivative discrepancy",dif)
    sel=(r>=20)&(r<=300)
    assert np.sum(sel)==222
    null=v*0
    W=np.array([1+null,null,null,v]).T
    U=np.array([J+v*H,null,null,H+v*K]).T
    # Default hyperbolic M1-FD (maxent) closure on all 372 radial locations
    Tm=reconstruct(U,W,closure='maxent')
    prod_m=np.stack([Tm[i][(slice(None),)+(2,)*i] for i in range(4)],axis=1)
    # Check weighted moment recovery (m = J+vF, jz = F+vK) relative to J
    rec_m=np.column_stack((prod_m[:,0]+v*prod_m[:,1],prod_m[:,1]+v*prod_m[:,2]))
    tgt_m=np.column_stack((U[:,0],U[:,3]))
    err_m=np.max(np.abs((rec_m-tgt_m)/J[:,None]))
    assert err_m<5e-13
    dm=np.abs((prod_m[:,2:]-arr[:,4:])/J[:,None])
    print('closure maxent max input res/J',err_m,'all means',dm.mean(0),
          'band means',dm[sel].mean(0),'max',dm.max(0),'worst radii',r[np.argmax(dm,axis=0)])
    results=[]
    for lam in [0,.5,1]:
        with localcontext() as cx:
            cx.prec=60
            ref=np.array([axial(row[1:],D(str(lam))) for row in arr])
        T=reconstruct(U,W,dilute=lam,closure='affine_cap')
        produced=np.stack([T[i][(slice(None),)+(2,)*i] for i in range(4)],axis=1)
        err=np.max(np.abs((ref-produced)/J[:,None]))
        assert err<5.e-14
        d=np.abs((ref[:,2:]-arr[:,4:])/J[:,None])
        results.append([*d.mean(0),*d[sel].mean(0),*d.max(0)])
        print('legacy lambda',lam,'scalar vs tensor',err,'worst radii',r[np.argmax(d,axis=0)])
    target=np.array([[.01695,.02829,.02814,.04708,.12046,.18889],
                     [.00743,.00689,.01146,.01059,.07343,.05848],
                     [.02017,.01522,.03207,.02329,.17274,.13847]])
    assert np.max(np.abs(np.array(results)-target))<5.001e-6
    print('legacy all means, band means, maxima')
    print(np.array(results))
    print('PASS 372 radial locations, maxent + 3 legacy closures, 4 components')
if __name__=='__main__':main()
