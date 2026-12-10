from pathlib import Path
import numpy as np,pandas as pd
from mle import fit,loglik,vasicek_mle
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
out=ROOT/'results/estimation';out.mkdir(exist_ok=True)
rows=[]; tests=[]
for path in sorted((ROOT/'data/chains').glob('*.npy')):
    s=path.stem.split('_'); port=s[1]; true=float(s[2][3:])
    d=np.load(path)[:100]; assert d.shape==(100,30,3)
    assert np.all(d[:,0,0]==100) and np.all(d[:,1:,0]==d[:,:-1,0]-d[:,:-1,1])
    assert np.all((d[:,:,1]>=0)&(d[:,:,1]<=d[:,:,0]))
    rr=[]
    for i,(N,k,p) in enumerate(d.transpose(0,2,1)):
        a=fit(N,k,p); a.update(dataset=i+1,portfolio=port,rho_true=true,p_empirical=k.sum()/N.sum(),p_expected_mean=p.mean())
        rr.append(a)
        if i<5:
            b=fit(N,k,p,256);tests.append(dict(portfolio=port,rho_true=true,dataset=i+1,rho_diff=abs(a['rho_hat']-b['rho_hat']),ll_diff=abs(a['loglik']-b['loglik'])))
    df=pd.DataFrame(rr);df.to_csv(out/f'Q1_{port}_{true:.2f}_paths.csv',index=False)
    r=df.rho_hat
    good=df[df.success]
    rows.append(dict(portfolio=port,rho_true=true,mean_rho=r.mean(),sd_rho=r.std(ddof=1),mean_score=good.score.mean(),mean_observed_information=good.observed_information.mean(),mean_model_se=good.se.mean(),rmse=np.sqrt(np.mean((r-true)**2)),mc_se=r.std(ddof=1)/np.sqrt(len(r)),success_ratio=df.success.mean(),boundary_count=(df.status=='boundary').sum(),n=len(r)))
    fig,ax=plt.subplots(figsize=(9,5));grid=np.linspace(0,max(.8,max(a["rho_hat"] for a in rr[:10])),121)
    for i in range(10):
        N,k,p=d[i].T; vals=np.array([loglik(N,k,p,z) for z in grid]); a=rr[i]; ax.plot(grid,vals-a['loglik'],label=f"{i+1}: rho={a['rho_hat']:.3f}")
    ax.axvline(true,color='black',ls='--',label='True rho');ax.set(xlabel='Asset correlation',ylabel='Log likelihood minus maximum',title=f'{port}, true rho={true:.2f} — first 10 datasets');ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig(out/f'Q2_{port}_{true:.2f}.png',dpi=170);plt.close(fig)
    print(port,true,rows[-1],flush=True)
pd.DataFrame(rows).to_csv(out/'Q1_summary.csv',index=False)
pd.DataFrame(tests).to_csv(out/'quadrature_checks.csv',index=False)
rows=[]
for path in sorted((ROOT/'data/continuous_vasicek').glob('*.npy')):
    _,port,n=path.stem.split('_');n=int(n[1:]);x=np.load(path);assert x.shape==(1000,n) and np.all((x>0)&(x<1))
    p,r=vasicek_mle(x)
    for label,a,true in [('PD',p,.005 if port=='IG' else .025),('rho',r,.15 if port=='IG' else .10)]:
        rows.append(dict(portfolio=port,n=n,parameter=label,true=true,mean=a.mean(),sd=a.std(ddof=1),rmse=np.sqrt(np.mean((a-true)**2)),mc_se=a.std(ddof=1)/np.sqrt(len(a))))
    pd.DataFrame({'p_hat':p,'rho_hat':r}).to_csv(out/f'Q42_{port}_n{n}_paths.csv',index=False)
pd.DataFrame(rows).sort_values(['portfolio','parameter','n']).to_csv(out/'Q42_MLE_summary.csv',index=False)
