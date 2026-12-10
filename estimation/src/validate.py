from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import binom,norm
from scipy.integrate import quad
from scipy.optimize import minimize
from mle import loglik,vasicek_mle
ROOT=Path(__file__).resolve().parents[2]
maxzero=maxquad=maxadapt=maxmle=0.
for path in sorted((ROOT/'data/chains').glob('*.npy')):
    s=path.stem.split('_'); port=s[1]; true=float(s[2][3:])
    d=np.load(path)[:100]; df=pd.read_csv(ROOT/'results/estimation'/f'Q1_{port}_{true:.2f}_paths.csv')
    for i,(N,k,p) in enumerate(d.transpose(0,2,1)):
        r=df.rho_hat[i]
        maxzero=max(maxzero,abs(loglik(N,k,p,0)-binom.logpmf(k,N,p).sum()))
        maxquad=max(maxquad,abs(loglik(N,k,p,r,256)-loglik(N,k,p,r,512) if r<.9 else 0))
        if i in [0,1,int(df.rho_hat.idxmax())]:
            ll=sum(np.log(quad(lambda z:np.exp(binom.logpmf(kt,nt,norm.cdf((norm.ppf(pt)-np.sqrt(r)*z)/np.sqrt(1-r))))*norm.pdf(z),-12,12,epsabs=1e-13)[0]) for nt,kt,pt in zip(N,k,p))
            maxadapt=max(maxadapt,abs(ll-loglik(N,k,p,r)))
for path in (ROOT/'data/continuous_vasicek').glob('*.npy'):
    x=np.load(path)
    p,r=vasicek_mle(x)
    for i in range(5):
        y=norm.ppf(x[i]); f=lambda a:-norm.logpdf(y,a[0],np.exp(a[1])).sum()
        o=minimize(f,[y.mean()+.01,np.log(y.std())+.05],method='BFGS',tol=1e-7)
        mu,ls=o.x; v=np.exp(2*ls)
        maxmle=max(maxmle,abs(p[i]-norm.cdf(mu/np.sqrt(1+v))),abs(r[i]-v/(1+v)))
checks={'rho=0 vs ordinary binomial (600 paths)':maxzero,'256 vs 512 nodes at fitted rho below 0.9 (adaptive above)':maxquad,'adaptive integration vs quadrature (selected paths including largest estimate)':maxadapt,'numerical normal MLE vs closed form (40 samples)':maxmle}
for name,v in checks.items():print(name, v)
assert maxzero<1e-8 and maxquad<1e-3 and maxadapt<1e-3 and maxmle<1e-5
print('PASS')
