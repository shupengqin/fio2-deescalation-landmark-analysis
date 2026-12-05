import os
from pathlib import Path
from copy import deepcopy
import re, json, shutil, zipfile, hashlib
import numpy as np
import pandas as pd

PKG=Path(__file__).resolve().parent.parent
P=PKG/'Data'
OUT=PKG/'Tables'
# Set SICDB_EXTRACT_DIR to the folder holding the authorized, previously reconstructed SICdb extracts.
B=Path(os.environ.get('SICDB_EXTRACT_DIR','path/to/authorized_sicdb_extracts'))

# Reproduce the existing high-coverage eligibility mask; no new model is fitted.
c=pd.read_pickle(B/'audited_reanalysis_v2/sicdb_cohort.pkl').reset_index(drop=True)
raw=pd.read_pickle(B/'audited_revision_v4_20260916/sic_embedded_raw_selected.pkl')
flags=pd.read_pickle(B/'audited_revision_v6_20260917/sic_quality_flags_private.pkl')
signals={}; flagged=set(flags.source_row_id.astype(int))
for r in raw.itertuples():
    if int(r.id) in flagged or pd.isna(r.rawdata):continue
    st=str(r.rawdata); bb=bytes.fromhex(st[2:] if st.startswith('0x') else st)
    assert len(bb)==240
    x=np.frombuffer(bb,dtype='<f4').copy()
    x[np.frombuffer(bb,dtype='<u4')==0]=np.nan
    x[(x<(21 if r.DataID==2283 else 1))|(x>100)]=np.nan
    signals[(r.CaseID,int(r.Offset/3600),r.DataID)]=x
empty=np.full(60,np.nan)
fixed=np.stack([np.stack([np.stack([signals.get((r.id,int(r.hr)+j,s),empty) for s in [2283,710]]) for j in range(8)]) for r in c.itertuples()])
dense=(np.isfinite(fixed[:,0,0]).sum(1)>=48)&(np.isfinite(fixed[:,1,0]).sum(1)>=48)&(np.isfinite(fixed[:,2:,1]).sum((1,2))>=288)
assert (int(dense.sum()),int(c.loc[dense,'pid'].nunique()))==(1849,1785)
assert (~dense).sum()==613
def quant(z):return f'{z.median():.1f} [{z.quantile(.25):.1f}, {z.quantile(.75):.1f}]'
rows=[['Cases, n',str(dense.sum()),str((~dense).sum())],
      ['Distinct patients, n',str(c.loc[dense,'pid'].nunique()),str(c.loc[~dense,'pid'].nunique())]]
for col,label in [('age','Age, source-coded years'),('fio2','Baseline FiO₂, %'),('sat','Baseline saturation, %'),('icu_hour','Time since ICU admission, h')]:
    rows.append([label,quant(c.loc[dense,col]),quant(c.loc[~dense,col])])
for col,label in [('A','Hourly-defined reduction, n/N (%)'),('hospital_mortality','Recorded hospital death, n/N (%)')]:
    cells=[]
    for mask in [dense,~dense]:
        z=c.loc[mask,col].dropna();cells.append(f'{int(z.sum())}/{len(z)} ({100*z.mean():.1f})')
    rows.append([label,*cells])
profile=pd.DataFrame(rows,columns=['Characteristic','High coverage','Not high coverage'])
profile.to_csv(OUT/'high_coverage_comparison.csv',index=False,encoding='utf-8-sig')

m=pd.read_csv(P/'fixed_population_metrics.csv');ph=pd.read_csv(P/'phase_specific_metrics.csv');tr=pd.read_csv(P/'exposure_transition_counts.csv')
report=[]
for exp in ['thinning','trailing_aggregation']:
    for k in [1,5,15,30,60]:
        z=m[(m.experiment==exp)&(m.interval==k)&m.operator.eq('mean')&m.population.eq('dense')].set_index('metric')
        t=tr[(tr.experiment==exp)&(tr.interval==k)&tr.operator.eq('mean')&tr.population.eq('dense')]
        ref=t[t.reference_class.eq(1)].groupby('offset').n.sum()
        assert ref.nunique()==1
        nref=int(ref.iloc[0])
        retain=t[t.reference_class.eq(1)&t.observed_class.eq(1)].n.sum()/(k*nref)
        pairs=ph[(ph.experiment==exp)&(ph.interval==k)&ph.operator.eq('mean')&ph.population.eq('dense')&ph.metric.eq('agreement')].n
        rr=z.loc['reduction_retention']
        report.append(dict(experiment=exp,interval=k,reference_reductions=nref,
            classifiable_percent=100*(1-z.loc['unavailable','phase_averaged_estimate']),
            paired_cases_min=int(pairs.min()),paired_cases_max=int(pairs.max()),
            conditional_retention_percent=100*rr.phase_averaged_estimate,
            conditional_retention_ci_low=100*rr.ci_low,conditional_retention_ci_high=100*rr.ci_high,
            full_reference_retention_percent=100*retain))
den=pd.DataFrame(report);den.to_csv(OUT/'classification_denominators.csv',index=False)
print(profile.to_string(index=False));print(den.to_string(index=False))
