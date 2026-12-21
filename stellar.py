"""Number-weighted one-group check on public Garching 25 Msun, 352 ms.
Read PROOF.md for source, normalization, angular interpolation and limitations.
"""
from pathlib import Path
import hashlib
from transport import *
from verify import now,vmax

folder=Path(__file__).resolve().parent/'snapshots'
source='https://wwwmpa.mpa-garching.mpg.de/ccsnarchive/data/Tamborra2017/data/25Msun/352ms/'
def inputs():
    label='_352ms_25Msun.dat'
    names=['velocity','radial_grid_centers','energy_bin_boundaries','angular_quantities_nue']
    files=[]
    for name in names:
        f=folder/(name+label)
        print(f.name,hashlib.sha256(f.read_bytes()).hexdigest())
        files.append(f)
    speed=np.loadtxt(files[0],skiprows=3).ravel()/2.99792458e10
    radius=np.loadtxt(files[1],skiprows=3).ravel()/1.e5
    eps=np.loadtxt(files[2],skiprows=3).ravel()
    assert eps[0]==0 and eps[-1]==380
    data=np.loadtxt(files[3],skiprows=4).reshape((372,784,6))
    assert len(radius)==len(speed)==len(data)
    assert np.allclose(data[:,:,0],radius[:,None],rtol=.00053)
    # Archive equations (3) and (6). The final angular row of each
    # block has a zero luminosity entry even when the density is nonzero.
    L=4*np.pi*2.99792458e10*(radius[:,None]*1e5)**2*data[:,:,5]
    ok=(L>0)&(data[:,:,2]>0)
    res=np.max(abs(data[:,:,2][ok]/L[ok]-1))
    missing=np.argwhere((L>0)&(data[:,:,2]==0))
    assert res<1.e-3 and np.all(missing[:,1]==783)
    print('redundant density check',ok.sum(),'max relative error',res,'zero luminosity with positive density',len(missing))
    return speed,radius,eps,data
def moments(data,eps,merge=None):
    # Integrate a piecewise linear interpolant times powers through mu^3.
    c=4*np.pi**2*(1.973269804e-11)**3/(np.diff(eps**3).sum()/3)
    z,w=np.polynomial.legendre.leggauss(3)
    rows=[];peaks=[]
    for block in data:
        mu,ind=np.unique(block[:,1],return_inverse=True)
        vals=np.bincount(ind,weights=block[:,5])*c/np.bincount(ind)
        if merge is not None:
            fn,fill=(np.maximum,-np.inf) if merge=='max' else (np.minimum,np.inf)
            vals.fill(fill)
            fn.at(vals,ind,block[:,5]*c)
        assert np.all((vals>=0)&(vals<=1)) and np.max(abs(mu))<=1
        peaks.append(np.max(vals))
        knots=np.unique(np.r_[-1.,mu,1.])
        half=np.diff(knots)/2
        xx=knots[:-1,None]+half[:,None]*(1+z)
        ww=w*half[:,None]/2
        f=np.interp(xx,mu,vals)
        rows.append([np.sum(ww*f*xx**i) for i in range(4)])
    print('peak range',min(peaks),max(peaks))
    return np.array(rows)
def compare(speed,radius,U,param,brief=False,closure='affine_cap'):
    J,H,K,L=U.T
    z=E[2];W=vector(np.ones_like(speed),speed[:,None]*z)
    target=vector(J+speed*H,(H+speed*K)[:,None]*z)
    u=reconstruct(target,W,dilute=param,closure=closure)
    P=np.stack([u[0],u[1][:,2],u[2][:,2,2],u[3][:,2,2,2]],axis=1)
    error=(P-U)/J[:,None]
    assert vmax((weighted(W,u)-target)/J[:,None])<1e-11
    print('closure',closure,'parameter',param,'max relative input error',vmax((weighted(W,u)-target)/J[:,None]))
    for low,high in [(0,1.e5),(20,300),(300,1000)]:
        sel=(radius>=low)&(radius<=high)
        t=error[sel]
        print('radial range',low,high,'N',sel.sum(),'signed min',t.min(0),'max',t.max(0),'mean absolute',abs(t).mean(0))
    if brief:return
    for f in [20,40,80,150,300,500]:
        i=np.argmin(abs(radius-f))
        print('radius',radius[i],'speed',speed[i],'J',J[i],'H/J',H[i]/J[i],
              'K/J',K[i]/J[i],'L/J',L[i]/J[i],'residuals',error[i])
    for j in (2,3):
        i=np.argmax(abs(error[:,j]))
        print('worst abs',j,'residual',error[i,j],'r',radius[i])
if __name__=='__main__':
    print('start',now(),np.__version__,source)
    v,r,e,data=inputs()
    U=moments(data,e)
    print('number of data points',len(U),'J range',min(U[:,0]),max(U[:,0]))
    compare(v,r,U,None,closure='maxent')
    for param in [0,.5,1]:compare(v,r,U,param,closure='affine_cap')
    for mode in ['min','max']:
        V=moments(data,e,mode)
        print('duplicate mode',mode)
        for low,high in [(0,1.e5),(20,300)]:
            sel=(r>=low)&(r<=high)
            print('max input change',low, high, np.max(abs(((V-U)/U[:,0,None])[sel]),0))
        compare(v,r,V,None,True,closure='maxent')
        compare(v,r,V,.5,True,closure='affine_cap')
    print('PASS',now())

