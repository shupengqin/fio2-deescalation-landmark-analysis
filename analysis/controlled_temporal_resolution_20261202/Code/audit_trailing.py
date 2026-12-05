from pathlib import Path
from zipfile import ZipFile
import importlib.util,json,io
import numpy as np
import pandas as pd

PKG=Path(__file__).resolve().parent.parent
P=PKG/'Audit'
P.mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('analysis',PKG/'Code/run_analysis.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
B=m.BASE;V=m.V
c=pd.read_pickle(B/'audited_reanalysis_v2/sicdb_cohort.pkl').reset_index(drop=True)
raw=pd.read_pickle(B/'audited_revision_v4_20260916/sic_embedded_raw_selected.pkl')
flags=pd.read_pickle(V/'sic_quality_flags_private.pkl');flagged=set(flags.source_row_id.astype(int))
signals={}
for r in raw.itertuples():
    if int(r.id) in flagged or pd.isna(r.rawdata):continue
    st=str(r.rawdata);bb=bytes.fromhex(st[2:] if st.startswith('0x') else st)
    assert len(bb)==240
    x=np.frombuffer(bb,dtype='<f4').copy();x[np.frombuffer(bb,dtype='<u4')==0]=np.nan
    x[(x<(21 if r.DataID==2283 else 1))|(x>100)]=np.nan
    signals[(r.CaseID,int(r.Offset/3600),r.DataID)]=x
empty=np.full(60,np.nan)
fixed=np.stack([np.stack([np.stack([signals.get((r.id,int(r.hr)+j,s),empty) for s in [2283,710]]) for j in range(8)]) for r in c.itertuples()])
f0,f1=fixed[:,0,0],fixed[:,1,0]
sat=fixed[:,2:,1].reshape(len(c),360)
dense=(np.isfinite(f0).sum(1)>=48)&(np.isfinite(f1).sum(1)>=48)&(np.isfinite(sat).sum(1)>=288)
keys=pd.read_pickle(V/'sic_signal_keys_private.pkl');ix=pd.Index(keys.key)
arr=np.load(V/'sic_candidate_signals_private.npy',mmap_mode='r')
idx=ix.get_indexer(c.id.to_numpy(dtype='int64')*100000+c.hr.to_numpy(dtype='int64')-1)
prev=arr[np.maximum(idx,0),0].copy();prev[idx<0]=np.nan
ref=m.classify(f0[:,-1],f1[:,-1]);reference=dense&(ref==1)
assert reference.sum()==234 and dense.sum()==1849
rows=[];vlist=[]
for p in range(60):
    a0=np.concatenate([prev,f0],axis=1)[:,60-p:120-p]
    a1=np.concatenate([f0,f1],axis=1)[:,60-p:120-p]
    b0=m.summary(a0,'last');b1=m.summary(a1,'last')
    b0[np.isfinite(a0).sum(1)<48]=np.nan;b1[np.isfinite(a1).sum(1)<48]=np.nan
    cl=m.classify(b0,b1);paired=reference&(cl!=3)
    v=np.where(paired,(cl==1).astype(float),np.nan);vlist.append(v)
    rows.append(dict(offset=p,reference_reductions=int(reference.sum()),classifiable_reference_reductions=int(paired.sum()),retained=int((paired&(cl==1)).sum()),conditional_retention=float(np.nanmean(v))))
vv=np.stack(vlist);counts=np.isfinite(vv).sum(0)
caseaverage=np.divide(np.nansum(vv,axis=0),counts,out=np.full(len(c),np.nan),where=counts>0)
retention=float(np.nanmean(caseaverage))
metrics=pd.read_csv(PKG/'Data/fixed_population_metrics.csv')
phases=pd.read_csv(PKG/'Data/phase_specific_metrics.csv')
transitions=pd.read_csv(PKG/'Data/exposure_transition_counts.csv')
reported=metrics.query("experiment=='trailing_aggregation' and interval==60 and operator=='last' and population=='dense' and metric=='reduction_retention'").iloc[0]
assert np.isclose(retention,reported.phase_averaged_estimate,atol=1e-12)
for row in rows:
    q=phases.query("experiment=='trailing_aggregation' and interval==60 and operator=='last' and population=='dense' and metric=='reduction_retention' and offset==@row['offset']") if False else phases[(phases.experiment=='trailing_aggregation')&(phases.interval==60)&(phases.operator=='last')&(phases.population=='dense')&(phases.metric=='reduction_retention')&(phases.offset==row['offset'])].iloc[0]
    assert int(q.n)==row['classifiable_reference_reductions'] and np.isclose(q.estimate,row['conditional_retention'])
assert rows[0]['retained']==234 and rows[0]['conditional_retention']==1
report={'status':'verified against original minute arrays and all 60 archived offsets',
        'zero_offset':rows[0], 'last_offset':rows[-1],
        'case_averaged_conditional_retention_percent':100*retention,
        'reported_conditional_retention_percent':100*float(reported.phase_averaged_estimate),
        'interpretation':'Nonzero offsets move window endpoints earlier while the reference stays at exact bin ends. Coverage controls classifiability. The published last-valid decline is not produced by coverage alone.'}
pd.DataFrame(rows).to_csv(P/'trailing_last_valid_offset_audit.csv',index=False)
(P/'trailing_last_valid_audit.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
