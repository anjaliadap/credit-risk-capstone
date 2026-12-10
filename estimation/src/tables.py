import pandas as pd
from pathlib import Path
p=Path(__file__).resolve().parents[2]/'results/estimation'
a=pd.read_csv(p/'Q1_summary.csv')
b=pd.read_csv(p/'Q42_MLE_summary.csv')
with open(p/'Presentation_tables.md','w') as f:
 f.write('# Q1 — Markov chain MLE\n\n')
 for port in ['IG','SG']:
  f.write(f'## {port}\n\n| True rho | Mean rho | SD | Score | Observed Fisher info | Model SE | Success |\n|---:|---:|---:|---:|---:|---:|---:|\n')
  for r in a[a.portfolio==port].itertuples():
   f.write(f'| {r.rho_true:.2f} | {r.mean_rho:.4f} | {r.sd_rho:.4f} | {r.mean_score:.2e} | {r.mean_observed_information:.2f} | {r.mean_model_se:.4f} | {r.success_ratio:.0%} |\n')
 f.write('\n# Q4.2 — Continuous Vasicek MLE rows (IMM identical)\n')
 for port in ['IG','SG']:
  for par in ['PD','rho']:
   f.write(f'\n## {port} {par}\n\n| N | Mean | SD | St.Error (RMSE) |\n|---:|---:|---:|---:|\n')
   for r in b[(b.portfolio==port)&(b.parameter==par)].itertuples():
    f.write(f'| {r.n} | {r.mean:.6f} | {r.sd:.6f} | {r.rmse:.6f} |\n')
