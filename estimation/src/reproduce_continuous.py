"""Reproduce original Part 1 continuous Vasicek Q4.2 input samples."""
from pathlib import Path
import numpy as np
from scipy.special import ndtri,ndtr
ROOT=Path(__file__).resolve().parents[2]
for port,p,rho,idx in [('IG',.005,.15,1),('SG',.025,.10,2)]:
    for n in [5,10,25,100]:
        rng=np.random.default_rng([20261210,2,idx,n])
        z=ndtri(rng.uniform(size=(1000,n)))
        x=ndtr((ndtri(p)-np.sqrt(rho)*z)/np.sqrt(1-rho))
        original=np.load(ROOT/'data/continuous_vasicek'/f'vasicek_{port}_n{n}.npy')
        np.testing.assert_allclose(x,original,rtol=1e-12,atol=1e-15)
print('Continuous Vasicek samples reproduced successfully.')
