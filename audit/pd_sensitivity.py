"""Q1 sensitivity: empirical pooled PD instead of annual rating-implied PD."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'estimation/src'))
from mle import loglik
rows=[]
for path in sorted((ROOT/'data/chains').glob('*.npy')):
    _,port,r=path.stem.split('_'); true=float(r[3:])
    estimates=[]
    for N,k,pbar in np.load(path)[:100].transpose(0,2,1):
        p=k.sum()/N.sum()
        if p<=0 or p>=1: continue
        pd_array=np.full_like(N,p)
        f=lambda rho:loglik(N,k,pd_array,rho,256)
        grid=np.linspace(0,.99,34); vals=np.array([f(r) for r in grid])
        i=vals.argmax()
        opt=minimize_scalar(lambda r:-f(r),bounds=(grid[max(0,i-1)],grid[min(len(grid)-1,i+1)]),method='bounded')
        r=max([(opt.x,-opt.fun),(0,f(0)),(.99,f(.99))],key=lambda a:a[1])[0]
        estimates.append((p,r))
    p,r=np.array(estimates).T
    rows.append(dict(portfolio=port,rho_true=true,valid=len(r),mean_empirical_pd=p.mean(),
                     mean_rho=r.mean(),sd_rho=r.std(ddof=1),rmse=np.sqrt(np.mean((r-true)**2))))
    print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(ROOT/'results/comparison/Q1_empirical_pd_sensitivity.csv',index=False)
