"""Output the exact paired-column table layout from assignment pp.3–5."""
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/comparison'
a=pd.read_csv(OUT/'Q41_summary.csv')
b=pd.read_csv(OUT/'Q42_finite_obligors.csv')
c=pd.read_csv(OUT/'Q42_summary.csv')
lines=['# Assignment-format Q4 tables','',
       'St.Error = root mean squared estimation error. SD = sample standard deviation.',
       '', '## Q4.1 — independent continuous Vasicek samples, 100 replications, T=30']

def paired_header(left,right):
    return [f'| Method | {left} Mean | SD | St.Error | {right} Mean | SD | St.Error |',
            '|---|---:|---:|---:|---:|---:|---:|']
def values(r):
    return f'{r["mean"]:.6f} | {r.sd:.6f} | {r.rmse:.6f}'
for method in ['DMM','IMM','QBE']:
    lines += ['',f'### {method}', '| IG input rho | Mean | SD | St.Error | SG input rho | Mean | SD | St.Error |','|---:|---:|---:|---:|---:|---:|---:|---:|']
    for ig,sg in zip([.15,.30,.45],[.10,.20,.35]):
        x=a[(a.portfolio=='IG')&(a.true==ig)&(a.method==method)&(a.parameter=='rho')].iloc[0]
        y=a[(a.portfolio=='SG')&(a.true==sg)&(a.method==method)&(a.parameter=='rho')].iloc[0]
        lines.append(f'| {ig:.2f} | {values(x)} | {sg:.2f} | {values(y)} |')
for finite,df,size in [(True,b,'N'),(False,c,'n')]:
    lines += ['', '## Q4.2 — '+('actual obligor count (primary, professor clarification)' if finite else 'continuous Vasicek lecture benchmark (sample length n)'),
              '1,000 replications per scenario.' + (' T=30, homogeneous obligors with replacement. IMM/QBE are continuity-corrected adaptations; correlation statistics exclude unidentified paths (see valid counts below).' if finite else ' Exact slide 243–245 formulas.')]
    for port in ['IG','SG']:
        for par in ['PD','rho']:
            lines += ['',f'### {port} — {par}']
            for n1,n2 in [(5,10),(25,100)]:
                lines += ['',*paired_header(f'{size}={n1}',f'{size}={n2}')]
                for method in df.method.unique():
                    x=df[(df.portfolio==port)&(df.parameter==par)&(df.method==method)&(df[size]==n1)].iloc[0]
                    y=df[(df.portfolio==port)&(df.parameter==par)&(df.method==method)&(df[size]==n2)].iloc[0]
                    lines.append(f'| {method} | {values(x)} | {values(y)} |')
            if finite and par=='rho':
                valid=df[(df.portfolio==port)&(df.parameter==par)&(df.method=='MLE (grid)')]
                lines.append('Valid correlation estimates out of 1,000: '+', '.join(f'N={r.N}: {r.valid}' for r in valid.itertuples())+'.')
(OUT/'Assignment_tables.md').write_text('\n'.join(lines)+'\n')
