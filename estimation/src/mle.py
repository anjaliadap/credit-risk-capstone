"""Gaussian-factor binomial likelihood, with start-of-year rating-implied PD."""
import numpy as np
from scipy.special import roots_hermitenorm, log_ndtr, logsumexp, gammaln, ndtri, ndtr
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
from functools import lru_cache
@lru_cache(None)
def nodes(order): return roots_hermitenorm(order)

def loglik(N,k,pbar,rho,order=0):
    N,k,pbar=np.broadcast_arrays(np.asarray(N),np.asarray(k),np.asarray(pbar))
    active=N>0
    N,k,pbar=N[active],k[active],pbar[active]
    if not 0<=rho<1 or np.any((pbar<=0)|(pbar>=1)): raise ValueError("invalid parameters")
    if rho>=.9 and order==0:
        from scipy.special import xlogy, xlog1py
        total=0.
        for nt,kt,pt in zip(N,k,pbar):
            c=gammaln(nt+1)-gammaln(kt+1)-gammaln(nt-kt+1)
            a=ndtri(pt)
            def integrand(z):
                q=(a-np.sqrt(rho)*z)/np.sqrt(1-rho)
                return np.exp(c+kt*log_ndtr(q)+(nt-kt)*log_ndtr(-q)-z*z/2)/np.sqrt(2*np.pi)
            prob=quad(integrand,-12,12,epsabs=1e-13,epsrel=1e-10)[0]
            total+=np.log(prob)
        return float(total)
    z,w=nodes(order or 256)
    z,w=z[w>0],w[w>0]
    a=(ndtri(pbar)[:,None]-np.sqrt(rho)*z)/np.sqrt(1-rho)
    logbin=gammaln(N+1)-gammaln(k+1)-gammaln(N-k+1)
    return float(np.sum(logbin+logsumexp(k[:,None]*log_ndtr(a)+(N-k)[:,None]*log_ndtr(-a)+np.log(w/np.sqrt(2*np.pi)),axis=1)))

def fit(N,k,pbar,order=128):
    f=lambda r:loglik(N,k,pbar,r,order)
    grid=np.linspace(0,.99,51); vals=np.array([f(r) for r in grid])
    candidates=[(grid[0],vals[0]),(grid[-1],vals[-1])]
    for i in range(1,len(grid)-1):
        if vals[i]>=max(vals[i-1],vals[i+1]):
            opt=minimize_scalar(lambda r:-f(r),bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-10})
            if opt.success:candidates.append((opt.x,-opt.fun))
    r,ll=max(candidates,key=lambda v:v[1])
    if r<=.65:
        f=lambda r:loglik(N,k,pbar,r,256)
        op=minimize_scalar(lambda r:-f(r),bounds=(max(0,r-.04),min(.99,r+.04)),method="bounded",options={"xatol":1e-10})
        r,ll=max([(op.x,-op.fun),(r,f(r)),(max(0,r-.04),f(max(0,r-.04)))],key=lambda v:v[1])
    else:
        f=lambda r:loglik(N,k,pbar,r,0)
        op=minimize_scalar(lambda r:-f(r),bounds=(max(0,r-.08),min(.99,r+.08)),method="bounded")
        r,ll=max([(op.x,-op.fun),(.99,f(.99)),(r,f(r))],key=lambda v:v[1])
    h=1e-4
    if r<h:
        score=(-3*f(r)+4*f(r+h)-f(r+2*h))/(2*h)
        info=-(2*f(r)-5*f(r+h)+4*f(r+2*h)-f(r+3*h))/h**2
    else:
        score=(f(r+h)-f(r-h))/(2*h)
        info=-(f(r+h)-2*f(r)+f(r-h))/h**2
    interior=h<r<.99-h
    success=interior and info>0 and abs(score)<.01
    return dict(rho_hat=r,loglik=ll,score=score,observed_information=info,se=1/np.sqrt(info) if interior and info>0 else np.nan,success=success,status='interior' if success else 'boundary' if not interior else 'diagnostic_failure')

def vasicek_mle(x):
    y=ndtri(x); mu=y.mean(axis=-1); v=y.var(axis=-1)
    return ndtr(mu/np.sqrt(1+v)),v/(1+v)
