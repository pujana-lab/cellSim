"""Importance reweighting within the support of the new ABC posterior; no extra simulations."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from common import *
from stability import ess
ap=argparse.ArgumentParser();ap.add_argument('rundir');a=ap.parse_args();r=Path(a.rundir)
status=json.loads((r/'STATUS.json').read_text());g=status['generation'];df=pd.read_csv(r/f'gen_{g:02d}.csv');w=df.weight.to_numpy();w=w/w.sum()
b=df.beta.to_numpy();m=df.mu.to_numpy();dl=df.delta_low.to_numpy()
scenarios={'final':np.ones(len(w)),'beta_001_009':((b>=.001)&(b<=.009)).astype(float),'delta_low_005_025':((dl>=.05)&(dl<=.25)).astype(float),'both':((b>=.001)&(b<=.009)&(dl>=.05)&(dl<=.25)).astype(float)}
quantities=PHYSICAL+['d','xi','tau1','tstar']
pp=r/'predictive'/'summary.csv'
if pp.exists():
    p=pd.read_csv(pp); assert len(p)==len(df) and np.array_equal(p.particle.to_numpy(),np.arange(len(df)))
else:p=None
# Exact induced probability under independently log-uniform rates.
prior_lt1=.5
rows=[]
for name,f in scenarios.items():
    z=w*f; support=float(w[f>0].sum()); total=z.sum(); row=dict(scenario=name,retained_mass=support,retained_particles=int((f>0).sum()),generation=g,status=status['status'])
    if total>0:
        z/=total;row.update(ess=ess(z),max_weight=float(z.max()),prob_xi_lt1=float(z[b<m].sum()))
        if name=='final':
            row['prior_prob_xi_lt1']=float(prior_lt1)
            v=row['prob_xi_lt1'];row['posterior_to_prior_odds_xi_lt1']=float((v/(1-v))/(prior_lt1/(1-prior_lt1))) if 0<v<1 else None
        for k in quantities:
            x=df[k].to_numpy(); ix=np.argsort(x); c=np.cumsum(z[ix]); row[k+'_mean']=float(z@x)
            for q,label in [(0.025,'lo'),(.5,'median'),(.975,'hi')]: row[k+'_'+label]=float(x[ix[min(np.searchsorted(c,q),len(ix)-1)]])
        if p is not None:
            for age in AGES:row[f'predictive_F{age}']=float(z@p[f'F{age}'])
            for k in ['majority_null','pure_null','pure_het','mixed','multifounder']:
                den=z@p.detected;row[k+'_conditional_pct']=float(100*(z@p[k])/den) if den else np.nan
    rows.append(row)
atomic_write_text(r/'prior_sensitivity.csv',pd.DataFrame(rows).to_csv(index=False))
print(pd.DataFrame(rows)[['scenario','retained_mass','retained_particles','ess','prob_xi_lt1']].to_string(index=False))
