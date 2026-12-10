"""Independent checks of committed datasets and numerical estimates."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri, log_ndtr, logsumexp, gammaln
from scipy.special import roots_legendre
from scipy.stats import norm
from scipy.optimize import minimize_scalar
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'simulation/src'))
sys.path.insert(0,str(ROOT/'estimation/src'))
from ratings import thresholds, transition_matrix
from moment_methods import second_moment, dmm, imm, qbe
from finite_comparison import count_mle

# Independently transcribed assignment matrix, p.1, percentages.
P=np.array([[90.05,9.20,.53,.03,.10,.03,.05,0],
 [.47,91.15,7.79,.46,.05,.06,.02,.02],
 [.02,1.54,93.18,4.84,.25,.10,.01,.05],
 [0,.07,3.23,92.62,3.40,.42,.10,.15],
 [.01,.02,.11,4.89,86.91,6.89,.55,.62],
 [0,.02,.07,.16,5.10,85.83,5.47,3.35],
 [0,0,.08,.15,.47,15.51,53.04,30.74]])
P/=P.sum(axis=1,keepdims=True)
np.testing.assert_allclose(transition_matrix(),P,atol=1e-15)
recovered=np.diff(np.concatenate([np.zeros((7,1)),ndtr(thresholds()[:7]),np.ones((7,1))],axis=1),axis=1)[:,::-1]
np.testing.assert_allclose(recovered,P,atol=1e-15)
assert np.all(np.isposinf(thresholds()[7]))
# Independent fixed-node Gauss-Legendre integration on [-12,12].
z,w=roots_legendre(384); z=z*12; lw=np.log(w*12)+norm.logpdf(z)
def ll(N,k,p,r):
    a=(ndtri(p)[:,None]-np.sqrt(r)*z)/np.sqrt(1-r)
    c=gammaln(N+1)-gammaln(k+1)-gammaln(N-k+1)
    return float(np.sum(c+logsumexp(k[:,None]*log_ndtr(a)+(N-k)[:,None]*log_ndtr(-a)+lw,axis=1)))

def summarize(a):
    return a.mean(),a.std(ddof=1)
lines=['# Independent numerical audit','',
       '## Part 1','- PASS: independent transcription of all 56 RTM cells; normalized row totals and exact inverse-threshold interval probabilities.']
max_pd=max_ll=max_gap=max_rho=max_score=0.
boundary=upper=0
q1=pd.read_csv(ROOT/'results/estimation/Q1_summary.csv')
for path in sorted((ROOT/'data/chains').glob('*.npy')):
    _,port,r=path.stem.split('_'); true=float(r[3:])
    a=np.load(path); diag=np.load(ROOT/'data/diagnostics'/f'diag_{port}_rho{true:.2f}.npz')
    cnt=diag['rating_counts']
    assert a.shape==(1000,30,3) and cnt.shape==(1000,31,8)
    N,k,p=a.transpose(2,0,1)
    np.testing.assert_array_equal(N,cnt[:,:-1,:7].sum(axis=2))
    np.testing.assert_array_equal(k,np.diff(cnt[:,:,7],axis=1))
    pd_expected=cnt[:,:-1,:7]@P[:,7]/N
    max_pd=max(max_pd,float(np.max(abs(p-pd_expected))))
    np.testing.assert_allclose(p,pd_expected,atol=1e-15)
    df=pd.read_csv(ROOT/'results/estimation'/f'Q1_{port}_{true:.2f}_paths.csv')
    s=q1[(q1.portfolio==port)&(q1.rho_true==true)].iloc[0]
    np.testing.assert_allclose([s.mean_rho,s.sd_rho,s.rmse,s.success_ratio],
       [df.rho_hat.mean(),df.rho_hat.std(ddof=1),np.sqrt(np.mean((df.rho_hat-true)**2)),df.success.mean()],atol=1e-12)
    for i,row in enumerate(df.itertuples()):
        n,kt,pt=a[i].T; r=row.rho_hat
        f=lambda r:ll(n,kt,pt,r)
        value=f(r); max_ll=max(max_ll,abs(value-row.loglik))
        grid=np.linspace(0,.99,34)
        g=np.array([f(x) for x in grid]); b=int(g.argmax())
        lo,hi=grid[max(0,b-1)],grid[min(len(grid)-1,b+1)]
        opt=minimize_scalar(lambda x:-f(x),bounds=(lo,hi),method='bounded',options={'xatol':1e-9})
        independent=max([(opt.x,-opt.fun),(0,f(0)),(.99,f(.99))],key=lambda q:q[1])
        max_gap=max(max_gap,independent[1]-value)
        max_rho=max(max_rho,abs(independent[0]-r))
        if row.success:
            score=(f(r+1e-5)-f(r-1e-5))/2e-5
            max_score=max(max_score,abs(score))
        elif r<1e-4:
            boundary+=1
            assert f(1e-4)<=value+1e-6
        else:
            assert r>.9899 and f(.9899)<=value+1e-6
            upper+=1
    print('Checked all 100 fitted paths:',port,true,flush=True)
assert max_ll<1e-3 and max_gap<1e-3 and max_rho<.005 and max_score<.02
lines+= [f'- PASS: all 180,000 annual portfolio records reconciled to survivor rating counts and PDs; max PD difference {max_pd:.3g}.',
         '', '## Part 2',
         f'- PASS: independently re-optimized all 600 paths using Gauss–Legendre quadrature and a global grid; max likelihood discrepancy {max_ll:.3g}, maximum optimality gap {max_gap:.3g}, max rho difference {max_rho:.3g}.',
         f'- PASS: max independent interior score {max_score:.3g}; {boundary} lower-bound and {upper} upper-bound optima satisfy the one-sided conditions.',
         '- PASS: all six Q1 summary rows reconcile to underlying estimates, including RMSE and success ratio.']
# Independently check the exact moments and QBE equation on all direct draws.
max_moment=max_quant=0.
direct=[np.load(path) for path in (ROOT/'data/continuous_vasicek').glob('*.npy')]
for idx,(p0,rhos) in enumerate([(.005,(.15,.30,.45)),(.025,(.1,.2,.35))],1):
    for rho0 in rhos:
        # Inverse CDF with the explicitly positive quantile convention.
        u=np.random.default_rng([20261210,41,idx,round(rho0*1000)]).uniform(size=(100,30))
        direct.append(ndtr((ndtri(p0)+np.sqrt(rho0)*ndtri(1-u))/np.sqrt(1-rho0)))
for x in direct:
    p,r=dmm(x)
    # Independent integral of conditional probability squared.
    aa=(ndtri(p)[:,None]-np.sqrt(r[:,None])*z)/np.sqrt(1-r[:,None])
    m2=(ndtr(aa)**2*np.exp(lw)).sum(axis=1)
    max_moment=max(max_moment,float(np.max(abs(m2-(x*x).mean(axis=1)))))
    pi,ri=imm(x); pq,rq=qbe(x)
    y=ndtri(x); mu=ndtri(pq)/np.sqrt(1-rq); sigma=np.sqrt(rq/(1-rq))
    max_quant=max(max_quant,float(np.max(abs(mu[None,:]+ndtri(np.array([.25,.75]))[:,None]*sigma[None,:]-np.quantile(y,[.25,.75],axis=1)))))
    np.testing.assert_allclose(ndtri(pi)/np.sqrt(1-ri),y.mean(axis=1),atol=1e-12)
    np.testing.assert_allclose(ri/(1-ri),y.var(axis=1),atol=1e-12)
assert max_moment<1e-10 and max_quant<1e-12
lines+=['','## Part 3',f'- PASS: all 8,600 continuous datasets independently satisfy DMM second moment (max error {max_moment:.3g}), IMM transformed moments and QBE quantile equations (max error {max_quant:.3g}).']
# Independent finite MLE reference on representative paths: compare full grid, including boundaries.
max_finite=max_order=0.
finite=pd.read_csv(ROOT/'results/comparison/Q42_finite_obligors.csv')
for port in ['IG','SG']:
    for n in [5,10,25,100]:
        a=np.load(ROOT/'data/finite_portfolio'/f'q42_homog_{port}_N{n}.npy')
        k=a[:,:,1].astype(int); p=k.mean(axis=1)/n
        valid=np.flatnonzero((p>0)&(p<1))
        chosen=valid[np.linspace(0,len(valid)-1,5,dtype=int)]
        r=count_mle(k[chosen],n,p[chosen])
        full=count_mle(k,n,p)
        higher=count_mle(k,n,p,order=768)
        max_order=max(max_order,float(np.nanmax(abs(full-higher))))
        row=finite[(finite.portfolio==port)&(finite.N==n)&(finite.method=='MLE (grid)')&(finite.parameter=='rho')].iloc[0]
        np.testing.assert_allclose([row['mean'],row.sd],[np.nanmean(full),np.nanstd(full,ddof=1)],atol=1e-12)
        for j,rj in zip(chosen,r):
            f=lambda rr:ll(np.full(30,n),k[j],np.full(30,p[j]),rr)
            grid=np.linspace(0,.99,199)
            v=np.array([f(rr) for rr in grid])
            max_finite=max(max_finite,float(v.max()-f(rj)))
        rows=finite[(finite.portfolio==port)&(finite.N==n)]
        assert (rows[rows.parameter=='rho'].valid==len(valid)).all()
        assert (rows[rows.parameter=='PD'].valid==len(k)).all()
assert max_finite<.002 and max_order<=.00501
lines += [f'- PASS: independent finite-binomial grid optimization on 40 representative paths (max log-likelihood gap {max_finite:.3g}); all eight scenario valid-count denominators verified; 512 vs 768-node grid estimates max difference {max_order:.3g} across all identifiable paths.',
          '', 'All independent audit assertions passed.']
(ROOT/'results/comparison/independent_audit.md').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines))
