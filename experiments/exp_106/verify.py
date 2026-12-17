import sys, tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'python'))
from common import *
import pandas as pd
root=Path(__file__).resolve().parent
r=pd.read_csv(root/'reference/confirmation_design.csv',float_precision='round_trip').query('setting==786').iloc[0]; p={k:float(r[k]) for k in PHYSICAL}; ref=pd.read_csv(root/'reference/setting_786.csv',float_precision='round_trip').head(40)
with tempfile.TemporaryDirectory() as td:
    a=Path(td)/'one.csv'; b=Path(td)/'four.csv';simulate_physical(default_bin(),p,40,int(r.seed),1,a);simulate_physical(default_bin(),p,40,int(r.seed),4,b); assert a.read_bytes()==b.read_bytes(); print('PASS 1 vs 4 threads: identical CSV')
    got=pd.read_csv(a,float_precision='round_trip'); cols=[c for c in ref if c not in ['thetaD2_tissue','z_thetaD2']]; pd.testing.assert_frame_equal(got[cols],ref[cols],check_dtype=False);np.testing.assert_allclose(got[['thetaD2_tissue','z_thetaD2']],ref[['thetaD2_tissue','z_thetaD2']],rtol=1e-12,atol=1e-12);print('PASS replay of 40 historical tissues (setting 786)')
    on=got.onset_year>0; assert (got.loc[on,'onset_lineages']>=1).all(); assert (got.loc[on,'onset_largest_lineage']<=got.loc[on,'onset_tumor_n']).all(); print('PASS lineage diagnostics')
u=np.random.default_rng(42).random((10000,10));d=derived(u);assert (d['muB']<d['muT']).any() and (d['muB']>d['muT']).any() and (d['delta0']>=0).all(); print('PASS prior constraints (10000 draws)')
# Verify exchangeability, support and exact corner feasibility.
import itertools
corners=np.array(list(itertools.product([0.,1.],repeat=10)))
c=derived(corners); assert np.min(c['delta0'])>0
for k in ['muB','muT']: np.testing.assert_allclose([c[k].min(),c[k].max()],[.001,.009],rtol=1e-14)
v=u.copy();v[:,[1,2]]=v[:,[2,1]];e=derived(v)
np.testing.assert_array_equal(d['muB'],e['muT']);np.testing.assert_array_equal(d['muT'],e['muB']);np.testing.assert_allclose(d['xi']*e['xi'],1)
print('PASS symmetric genetic priors; all 1024 corners feasible; min delta0',c['delta0'].min())
with tempfile.TemporaryDirectory() as td:
    for i,(ub,ut) in enumerate([(0,1),(1,0),(1,1),(0,0)]):
        x=np.full(10,.5);x[0]=0;x[1]=ub;x[2]=ut
        F,score,on=simulate(default_bin(),x,20,264*STRIDE+i*20,threads=4,raw=Path(td)/f'corner{i}.csv')
        assert np.isfinite(score) and np.all(np.diff(F)>=0)
        print('PASS genetic corner',ub,ut,'wSSE',score)
