"""Fresh independent tissues; raw files are checkpoints. Run only on a completed calibration."""
import argparse, json, hashlib, fcntl
from pathlib import Path
import pandas as pd, numpy as np
from common import *
ap=argparse.ArgumentParser();ap.add_argument('rundir');ap.add_argument('--threads',type=int,default=1);ap.add_argument('--tissues',type=int,default=2000);ap.add_argument('--bin',default=None);a=ap.parse_args()
r=Path(a.rundir); s=json.loads((r/'settings.json').read_text()); status=json.loads((r/'STATUS.json').read_text()); g=status['generation']; path=r/f'gen_{g:02d}.csv'; P=pd.read_csv(path,float_precision='round_trip'); assert len(P)==s['n'] and 1<=a.tissues<=2000
binary=default_bin(a.bin); assert hashlib.sha256(Path(binary).read_bytes()).hexdigest()==s['engine_sha256']
out=r/'predictive';out.mkdir(exist_ok=True);lock=open(out/'.lock','a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
settings=dict(tissues=a.tissues,posterior_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),engine_sha256=s['engine_sha256'])
if (out/'settings.json').exists(): assert json.loads((out/'settings.json').read_text())==settings
else: atomic_write_json(out/'settings.json',settings)
rows=[]
for i,row in P.iterrows():
    p={k:float(row[k]) for k in PHYSICAL}; tid=predictive_tissue_id(s['analysis_id'],i); raw=out/f'particle_{i:04d}.csv'
    if not raw.exists():
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            chunks=[]
            for k in range(0,a.tissues,1000):
                f=Path(td)/f'{k}.csv'; simulate(binary,row[NAMES].to_numpy(dtype=float),min(1000,a.tissues-k),tid+k,s['fixed'],a.threads,f); chunks.append(pd.read_csv(f,float_precision='round_trip'))
            atomic_write_text(raw,pd.concat(chunks,ignore_index=True).to_csv(index=False,float_format='%.17g'))
    df=pd.read_csv(raw,float_precision='round_trip'); assert len(df)==a.tissues and np.array_equal(df.seed.to_numpy(),np.arange(tid,tid+a.tissues,dtype=np.int64)); assert (df.cap_violation==0).all()
    onset=df.onset_year>0; t=df.loc[onset,'onset_tumor_n']; b=df.loc[onset,'onset_null_n']; maj=2*b>t
    z=dict(particle=i,weight=row.weight,**p,d=row.d,xi=row.xi,tau1=row.tau1,tstar=row.tstar,n=a.tissues,tissue_id0=tid,detected=int(onset.sum()),majority_null=int(maj.sum()),pure_null=int((b==t).sum()),pure_het=int((b==0).sum()),mixed=int(((b>0)&(b<t)).sum()),majority_with_ge25het=int((maj&(4*(t-b)>=t)).sum()),multifounder=int((df.loc[onset,'onset_lineages_ge10pct']>=2).sum()))
    for age in AGES: z[f'F{age}']=100*((df.onset_year>0)&(df.onset_year<=age)).mean()
    z['wsse']=float(sum(((np.array([z[f'F{x}'] for x in AGES])-OBS)/SIG)**2)); rows.append(z)
    atomic_write_text(out/'summary.csv',pd.DataFrame(rows).to_csv(index=False,float_format='%.17g'))
    if (i+1)%10==0 or i+1==len(P): print(f'PPC {i+1}/{len(P)}',flush=True)
D=pd.DataFrame(rows); w=D.weight.to_numpy();w=w/w.sum()
def q(x,p):
    x=np.asarray(x); ix=np.argsort(x);return float(np.interp(p,np.cumsum(w[ix])-w[ix]/2,x[ix]))
report={'calibration_status':status['status'],'generation':g,'particles':len(D),'tissues_per_particle':a.tissues,'penetrance':[dict(age=x,mean=float(np.dot(w,D[f'F{x}'])),median=q(D[f'F{x}'],.5),lo=q(D[f'F{x}'],.025),hi=q(D[f'F{x}'],.975)) for x in AGES]}
for k in ['majority_null','pure_null','pure_het','mixed','multifounder','majority_with_ge25het']:
    den='majority_null' if k=='majority_with_ge25het' else 'detected'; report[k+'_conditional_pct']=float(100*np.dot(w,D[k])/np.dot(w,D[den])) if np.dot(w,D[den])>0 else None
atomic_write_json(out/'posterior_predictive.json',report)
