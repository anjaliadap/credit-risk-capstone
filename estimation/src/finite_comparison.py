"""Supplemental Q4.2: vary actual obligor count, with 30 annual observations."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtri, roots_hermitenorm, logsumexp, log_ndtr
from scipy.optimize import brentq
from moment_methods import second_moment, imm, qbe

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/comparison"

def count_mle(k, n, p, order=512):
    """Plug-in PD, grid likelihood; binomial coefficients cancel across rho."""
    grid = np.linspace(0, .99, 199)
    z, w = roots_hermitenorm(order)
    z, w = z[w > 0], w[w > 0]
    logw = np.log(w / np.sqrt(2*np.pi))
    result = np.full(len(k), np.nan)
    for pi in np.unique(p[(p > 0) & (p < 1)]):
        idx = np.flatnonzero(p == pi)
        counts = k[idx]
        values = np.unique(counts)
        hist = (counts[:,:,None] == values).sum(axis=1)
        a = (ndtri(pi) - np.sqrt(grid[:,None])*z)/np.sqrt(1-grid[:,None])
        log_prob = logsumexp(logw[None,None,:] +
            values[None,:,None]*log_ndtr(a[:,None,:]) +
            (n-values[None,:,None])*log_ndtr(-a[:,None,:]), axis=2)
        result[idx] = grid[np.argmax(hist @ log_prob.T, axis=1)]
    return result

def main():
    rows = []
    for port, true_p, true_rho in [('IG', .005, .15), ('SG', .025, .10)]:
        for n in (5,10,25,100):
            data = np.load(ROOT / 'data/finite_portfolio' / f'q42_homog_{port}_N{n}.npy')
            assert data.shape == (1000,30,3) and np.all(data[:,:,0]==n)
            k = data[:,:,1].astype(int)
            p = k.mean(axis=1)/n
            m2 = (k*(k-1)).mean(axis=1)/(n*(n-1))
            d = np.array([np.nan if pi in (0,1) else
                          0. if mi <= pi*pi else
                          1. if mi >= pi else
                          brentq(lambda r: second_moment(pi,r)-mi,0,1)
                          for pi,mi in zip(p,m2)])
            # Continuity correction only for transformed estimators.
            x = (k+.5)/(n+1)
            m, q = imm(x), qbe(x)
            valid = (p>0)&(p<1)
            methods = {'MLE (grid)': (p,count_mle(k,n,p)),
                       'DMM (factorial)': (p,d),
                       'IMM (smoothed)': (m[0],np.where(valid,m[1],np.nan)),
                       'QBE (smoothed)': (q[0],np.where(valid,q[1],np.nan))}
            for method,(ph,rh) in methods.items():
                for par,arr,true in [('PD',ph,true_p),('rho',rh,true_rho)]:
                    a = arr[np.isfinite(arr)]
                    assert np.all((a>=0)&(a<=1))
                    rows.append(dict(portfolio=port,N=n,T=30,repetitions=len(k),
                                     method=method,parameter=par,true=true,
                                     valid=len(a),mean=a.mean(),sd=a.std(ddof=1),
                                     rmse=np.sqrt(np.mean((a-true)**2))))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'Q42_finite_obligors.csv',index=False)
    print('Finite-obligor supplemental comparison complete; parameter bounds passed.')

if __name__=='__main__':
    main()
