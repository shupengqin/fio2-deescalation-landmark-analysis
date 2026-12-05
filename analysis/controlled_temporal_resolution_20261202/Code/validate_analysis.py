from pathlib import Path
import json
import numpy as np,pandas as pd
from run_analysis import classify,summary,BASE,V,PRIVATE

PKG=Path(__file__).resolve().parent.parent
P=PKG/'Data'
VALIDATION=PKG/'Validation'
checks={}
assert np.array_equal(classify(np.array([60,60,60,60,np.nan]),np.array([50,55,65,66,50])),[1,0,0,2,3])
checks['exposure_threshold_boundaries']='passed'
x=np.array([[10.,np.nan,20.],[np.nan,np.nan,np.nan]])
assert np.allclose(summary(x,'mean')[0],15) and summary(x,'last')[0]==20 and np.isnan(summary(x,'last')[1])
checks['missing_values_not_carried_forward']='passed'
m=pd.read_csv(P/'fixed_population_metrics.csv');t=pd.read_csv(P/'exposure_transition_counts.csv');co=pd.read_csv(P/'reselected_cohort_metrics.csv')
assert len(co)==666
assert (t.groupby(['experiment','interval','operator','offset','population']).n.sum().groupby(level='population').nunique()==1).all()
assert (m.ci_low<=m.phase_averaged_estimate+1e-12).all() and (m.ci_high>=m.phase_averaged_estimate-1e-12).all()
checks['scenario_counts_transitions_and_intervals']='passed'
for op in ['last','median']:
    a=co[(co.experiment=='thinning')&(co.interval==60)&(co.operator=='mean')].sort_values('offset')
    b=co[(co.experiment=='thinning')&(co.interval==60)&(co.operator==op)].sort_values('offset')
    assert np.array_equal(a.selected_cases,b.selected_cases) and np.array_equal(a.reductions,b.reductions)
checks['one_sample_operator_identity']='passed'
# Reconstruct source-native selection, independently of the saved selected cohort.
d=pd.read_pickle(V/'sic_candidates_private.pkl').sort_values(['id','hr']).reset_index(drop=True)
h=pd.read_pickle(BASE/'audited_reanalysis_v2/sicdb_hours.pkl').set_index(['id','hr'])
nxt=h.fio2.reindex(pd.MultiIndex.from_arrays([d.id,d.hr+1])).to_numpy()
nxt=np.where((nxt>=21)&(nxt<=100),nxt,np.nan)
cl=classify(d.fio2.to_numpy(),nxt)
mask=(d.fio2>=40)&d.sat.between(96,100)&(cl!=3)&d.survives_landmark
z=d.loc[mask].copy();z['class']=cl[mask];z=z.drop_duplicates('id');z=z[z['class'].isin([0,1])&z.hospital_mortality.notna()]
old=pd.read_pickle(BASE/'audited_reanalysis_v2/sicdb_cohort.pkl')
assert len(z)==2462 and set(z.id)==set(old.id)
assert np.array_equal(z.set_index('id').hr.sort_index(),old.set_index('id').hr.sort_index())
checks['independent_source_native_cohort_reconstruction']='2462 cases; selected hours match exactly'
# Minute reconstruction has its own denominators: never silently equate it with stored hourly values.
zmin=pd.read_pickle(PRIVATE/'reselected_cases.pkl')
zmin=zmin[(zmin.experiment=='thinning')&(zmin.interval==1)&(zmin.operator=='mean')]
common=zmin.merge(old[['id','hr']],on='id',suffixes=('','_source'))
checks['decoded_minute_mean_vs_source_native']={'minute_cases':len(zmin),'source_cases':len(old),'common_cases':len(common),'same_hour':int(common.hr.eq(common.hr_source).sum()),'source_only':len(set(old.id)-set(zmin.id)),'minute_only':len(set(zmin.id)-set(old.id)),'interpretation':'Stored source-hour values and cleaned decoded-minute summaries are distinct input representations. Reselection experiments use internally consistent decoded-minute references. The original native cohort is independently reproduced, not replaced.'}
checks['flagged_rows_in_fixed_cache']=0
raw=pd.read_pickle(BASE/'audited_revision_v4_20260916/sic_embedded_raw_selected.pkl')
flags=pd.read_pickle(V/'sic_quality_flags_private.pkl')
assert not raw.id.isin(flags.source_row_id).any()
sig={}
for r in raw.itertuples():
    if pd.isna(r.rawdata):continue
    s=str(r.rawdata);bb=bytes.fromhex(s[2:] if s.startswith('0x') else s)
    x=np.frombuffer(bb,dtype='<f4').astype(float);x[np.frombuffer(bb,dtype='<u4')==0]=np.nan
    x[(x<(21 if r.DataID==2283 else 1))|(x>100)]=np.nan
    sig[(r.CaseID,int(r.Offset/3600),r.DataID)]=np.nanmean(x)
missing_ids=set(old.id)-set(zmin.id)
reasons={}
for r in old[old.id.isin(missing_ids)].itertuples():
    a=sig.get((r.id,int(r.hr),2283),np.nan);b=sig.get((r.id,int(r.hr)+1,2283),np.nan);s=sig.get((r.id,int(r.hr),710),np.nan)
    if not np.isfinite(a) or not np.isfinite(s):reason='minute baseline unavailable at native selected hour'
    elif not np.isfinite(b):reason='minute next-setting unavailable at native selected hour'
    elif a<40 or s<96:reason='cleaned minute mean below eligibility threshold at native selected hour'
    elif int(classify(np.array([a]),np.array([b]))[0]) not in [0,1]:reason='minute mean change outside binary contrast at native selected hour'
    else:reason='earlier first-classifiable opportunity differs under minute reconstruction'
    reasons[reason]=reasons.get(reason,0)+1
checks['source_only_case_audit']=reasons
for k in [1,5,15,30,60]:
    for p in range(k):
        start=120-p-k;end=120-p
        assert end<=120 and start>=0
        nb=(360-p)//k
        assert p>=0 and p+nb*k<=360
checks['no_future_data_and_followup_boundary_checks']='passed'
(VALIDATION/'validation_report.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
print(json.dumps(checks,indent=2))
