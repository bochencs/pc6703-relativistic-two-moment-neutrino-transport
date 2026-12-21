"""Exact rational spot checks of all 40 unweighted tensor entries.
Only the solver input rounding and solver itself use floating point.
"""
from fractions import Fraction as F
from itertools import product
from transport import np,reconstruct
from verify import now

def cap(h,d):
    # Integrate z^k on the axial interval, then use rotational covariance.
    a=1-2*h
    z=[(1-a**(k+1))/(2*(k+1)) for k in range(4)]
    P=(z[0]-z[2])/2
    T=(z[1]-z[3])/2
    out={():z[0]}
    for i,j,k in product(range(3),repeat=3):
        out[i,]=z[1]*d[i]
        out[i,j]=P*(i==j)+(z[2]-P)*d[i]*d[j]
        out[i,j,k]=(z[3]-3*T)*d[i]*d[j]*d[k]+T*(
            (i==j)*d[k]+(i==k)*d[j]+(k==j)*d[i])
    return out
def hemi(d,beta):
    # Mixture of a half sphere with 0.5*(1+d.n), exact when v.d=0.
    out=cap(F(1,2),d)
    for idx in out:
        if not idx:y=F(1,2)
        elif len(idx)==1:y=d[idx[0]]/6
        elif len(idx)==2:y=F(int(idx[0]==idx[1]),6)
        else:
            i,j,k=idx
            y=((i==j)*d[k]+(i==k)*d[j]+(k==j)*d[i])/30
        out[idx]=out[idx]*beta+y*(1-beta)
    return out
def check(title,body,v,scale,dilute=F(1,2),closure='maxent'):
    y=[body[idx]+sum(v[i]*body[idx+(i,)] for i in range(3))
       for idx in [(),(0,),(1,),(2,)]]
    # Convert the exact intended input to binary64, including the boost.
    u=reconstruct(np.array(y,float),np.array([1,*v],float),dilute=float(dilute),closure=closure)
    norms=[]
    for j in range(4):
        err=max(abs(F.from_float(float(u[j][k]))-body[k])
                for k in product(range(3),repeat=j))
        norms.append(err/scale)
    print(title,'errors/scale',list(map(float,norms)),'scale',str(scale))
    return max(norms)
if __name__=='__main__':
    print(now(),np.__version__)
    d=[F(j,7) for j in (2,3,6)]
    v=[F(-19,25),F(7,25),F(-1,2)]
    for h in [F(1,10**20),F(13,100),F(4,5),1-F(1,10**9)]:
        e=check('saturated '+str(h),cap(h,d),v,min(h,1-h),closure='maxent')
        assert e<(F(1,10**6) if 1-h<F(1,100) else F(1,10**12))
    for beta in [F(1,5),F(3,5),F(9,10)]:
        e=check('legacy mixed '+str(beta),hemi(d,beta),[F(3,4),F(-1,2),F(0)],F(1,2),closure='affine_cap')
        assert e<F(1,10**13)
    h=F(1,17)
    b=F(1,10**15)
    x=cap(h,d)
    e=check('legacy diluted oblique cone',{k:w*b for k,w in x.items()},[F(0)]*3,h*b,F(1),closure='affine_cap')
    assert e<F(1,10**13)
    print('PASS',now())

