from pathlib import Path
import os
import hashlib, json, warnings, time
import numpy as np
import pandas as pd

warnings.filterwarnings('ignore', category=RuntimeWarning)
# Set SICDB_EXTRACT_DIR to the folder holding the authorized, previously reconstructed SICdb extracts.
BASE=Path(os.environ.get('SICDB_EXTRACT_DIR','path/to/authorized_sicdb_extracts'))
V=BASE/'audited_revision_v6_20260917'
PKG=Path(__file__).resolve().parent.parent
OUT=PKG/'Data'
VALIDATION=PKG/'Validation'
PRIVATE=PKG/'private'
# Create output folders only when executing the analysis, not when importing helpers.
SEED=20261202
K=[1,5,15,30,60]; OPS=['mean','last','median']

def classify(a,b):
    delta=b-a
    return np.where(~np.isfinite(delta),3,np.where(delta<=-10,1,np.where(abs(delta)<=5,0,2))).astype('int8')

def summary(x,op):
    if op=='mean': return np.nanmean(x,axis=-1,dtype=np.float64)
    if op=='median': return np.nanmedian(x,axis=-1)
    valid=np.isfinite(x); idx=x.shape[-1]-1-np.argmax(valid[...,::-1],axis=-1)
    z=np.take_along_axis(x,idx[...,None],axis=-1)[...,0].copy()
    z[~valid.any(axis=-1)]=np.nan
    return z

def main():
    for folder in [OUT, VALIDATION, PRIVATE]: folder.mkdir(parents=True, exist_ok=True)
    start=time.time()
    keys=pd.read_pickle(V/'sic_signal_keys_private.pkl')
    ix=pd.Index(keys.key)
    arr=np.load(V/'sic_candidate_signals_private.npy').copy()
    source_ids=np.load(V/'sic_source_row_ids_private.npy')
    flags=pd.read_pickle(V/'sic_quality_flags_private.pkl')
    for r in flags.itertuples():
        i=ix.get_indexer([r.case_id*100000+r.hr])[0]; j=0 if r.signal==2283 else 1
        if i>=0 and source_ids[i,j]==r.source_row_id: arr[i,j]=np.nan
    def get(ids,hrs):
        idx=ix.get_indexer(np.asarray(ids,dtype='int64')*100000+np.asarray(hrs,dtype='int64'))
        z=arr[np.maximum(idx,0)].copy();z[idx<0]=np.nan;return z
    d=pd.read_pickle(V/'sic_candidates_private.pkl').sort_values(['id','hr']).reset_index(drop=True)
    c=pd.read_pickle(BASE/'audited_reanalysis_v2/sicdb_cohort.pkl').reset_index(drop=True)
    raw=pd.read_pickle(BASE/'audited_revision_v4_20260916/sic_embedded_raw_selected.pkl')
    signals={}
    flagged_source_rows=set(flags.source_row_id.astype(int))
    for r in raw.itertuples():
        if int(r.id) in flagged_source_rows:continue
        if pd.isna(r.rawdata):continue
        s=str(r.rawdata); b=bytes.fromhex(s[2:] if s.startswith('0x') else s)
        assert len(b)==240
        x=np.frombuffer(b,dtype='<f4').copy(); x[np.frombuffer(b,dtype='<u4')==0]=np.nan
        x[(x<(21 if r.DataID==2283 else 1))|(x>100)]=np.nan
        signals[(r.CaseID,int(r.Offset/3600),r.DataID)]=x
    empty=np.full(60,np.nan)
    fixed=np.stack([np.stack([np.stack([signals.get((r.id,int(r.hr)+j,s),empty) for s in [2283,710]]) for j in range(8)]) for r in c.itertuples()])
    f0,f1=fixed[:,0,0],fixed[:,1,0]
    sat=fixed[:,2:,1].reshape(len(c),360)
    dense=(np.isfinite(f0).sum(1)>=48)&(np.isfinite(f1).sum(1)>=48)&(np.isfinite(sat).sum(1)>=288)
    c0=get(d.id,d.hr);c1=get(d.id,d.hr+1);cp=get(d.id,d.hr-1)
    prev_fixed=get(c.id,c.hr-1)
    # Independent reproduction of previously published class retention.
    last_cls=classify(summary(f0,'last'),summary(f1,'last'))
    check=dict(original_cases=len(c),original_reductions=int(c.A.sum()),paired_reductions=int(((c.A==1)&(last_cls!=3)).sum()),retained_reductions=int(((c.A==1)&(last_cls==1)).sum()),dense_cases=int(dense.sum()),dense_patients=int(c.loc[dense,'pid'].nunique()))
    assert (check['original_cases'],check['original_reductions'],check['paired_reductions'],check['retained_reductions'])==(2462,501,494,237),check
    print('INPUT_QA',check,flush=True)
    # Cluster counts: all cases from the sampled patient receive the same multiplicity.
    pids,inv=np.unique(c.pid,return_inverse=True);rng=np.random.default_rng(SEED)
    boot=rng.multinomial(len(pids),np.full(len(pids),1/len(pids)),size=1000).astype('float32')
    def ci(vals):
        good=np.isfinite(vals)
        if not good.any():return (np.nan,np.nan)
        totals=np.bincount(inv[good],weights=vals[good],minlength=len(pids))
        counts=np.bincount(inv[good],minlength=len(pids))
        bs=(boot@totals)/(boot@counts)
        return np.quantile(bs,[.025,.975])
    refs={};metrics=[];phases=[];flows=[];transitions=[];cohort_refs={};private_cohorts=[]
    for exp in ['thinning','trailing_aggregation']:
        for k in K:
            for op in OPS:
                accum={}; counts={};phase_est={}
                for p in range(k):
                    if exp=='thinning':
                        b0=summary(f0[:,p::k],op);b1=summary(f1[:,p::k],op)
                        ds0=summary(c0[:,:,p::k],op);ds1=summary(c1[:,:,p::k],op)
                        follow=summary(fixed[:,2:,1,p::k],op)
                    else:
                        startidx=120-p-k;stopidx=120-p
                        a0=np.concatenate([prev_fixed[:,0],f0],axis=1)[:,startidx:stopidx]
                        a1=np.concatenate([f0,f1],axis=1)[:,startidx:stopidx]
                        b0=summary(a0,op);b1=summary(a1,op)
                        b0[np.isfinite(a0).sum(1)<np.ceil(.8*k)]=np.nan
                        b1[np.isfinite(a1).sum(1)<np.ceil(.8*k)]=np.nan
                        x0=np.concatenate([cp,c0],axis=2)[:,:,startidx:stopidx]
                        x1=np.concatenate([c0,c1],axis=2)[:,:,startidx:stopidx]
                        ds0=summary(x0,op);ds1=summary(x1,op)
                        ds0[np.isfinite(x0).sum(2)<np.ceil(.8*k)]=np.nan
                        ds1[np.isfinite(x1).sum(2)<np.ceil(.8*k)]=np.nan
                        nblock=(360-p)//k
                        xx=sat[:,p:p+nblock*k].reshape(len(c),nblock,k)
                        follow=summary(xx,op);follow[np.isfinite(xx).sum(2)<np.ceil(.8*k)]=np.nan
                    cl=classify(b0,b1)
                    available=np.isfinite(follow).any(1)
                    events={t:np.where(available,np.any(follow<t,axis=1).astype(float),np.nan) for t in [88,90]}
                    key=(exp,op)
                    if k==1: refs[key]=(cl.copy(),{t:v.copy() for t,v in events.items()})
                    refcl,refev=refs[key]
                    for pop,mask in [('dense',dense),('all_original',np.ones(len(c),bool))]:
                        paired=mask&(cl!=3)&(refcl!=3)
                        vals={'agreement':np.where(paired,(cl==refcl).astype(float),np.nan),
                              'reduction_retention':np.where(paired&(refcl==1),(cl==1).astype(float),np.nan),
                              'unavailable':np.where(mask,(cl==3).astype(float),np.nan)}
                        for t in [88,90]:
                            both=mask&np.isfinite(events[t])&np.isfinite(refev[t])
                            vals[f'low{t}_prevalence']=np.where(mask,events[t],np.nan)
                            vals[f'low{t}_paired_difference']=np.where(both,events[t]-refev[t],np.nan)
                        for name,v in vals.items():
                            ak=(pop,name)
                            if ak not in accum:accum[ak]=np.zeros(len(c));counts[ak]=np.zeros(len(c),int);phase_est[ak]=[]
                            ok=np.isfinite(v);accum[ak][ok]+=v[ok];counts[ak][ok]+=1
                            est=float(np.nanmean(v))
                            phase_est[ak].append(est)
                            phases.append(dict(experiment=exp,interval=k,operator=op,offset=p,population=pop,metric=name,n=int(ok.sum()),estimate=est))
                        for a in range(4):
                            for b in range(4):
                                n=int((mask&(refcl==a)&(cl==b)).sum())
                                if n:transitions.append(dict(experiment=exp,interval=k,operator=op,offset=p,population=pop,reference_class=a,observed_class=b,n=n))
                    # Reapply first classifiable opportunity in the existing candidate universe.
                    eligible=(ds0[:,0]>=40)&(ds0[:,1]>=96)&(ds0[:,1]<=100)
                    dc=classify(ds0[:,0],ds1[:,0])
                    good=eligible&(dc!=3)&d.survives_landmark.to_numpy()
                    z=d.loc[good,['id','pid','hr','age','icu_hour','hospital_mortality']].copy()
                    z['class']=dc[good];z['starting_fio2']=ds0[good,0]
                    eligible_cases=d.loc[eligible,'id'].nunique()
                    z=z.drop_duplicates('id');first_n=len(z)
                    z=z[z['class'].isin([0,1])&z.hospital_mortality.notna()].copy()
                    if k==1:cohort_refs[key]=z.copy()
                    ref=cohort_refs[key]
                    shared=z.merge(ref[['id','hr']],on='id',suffixes=('','_ref'))
                    union=len(z)+len(ref)-len(shared)
                    flows.append(dict(experiment=exp,interval=k,operator=op,offset=p,eligible_cases=int(eligible_cases),first_classifiable_cases=first_n,selected_cases=len(z),patients=z.pid.nunique(),reductions=int((z['class']==1).sum()),reduction_fraction=float((z['class']==1).mean()),age_median=float(z.age.median()),starting_fio2_median=float(z.starting_fio2.median()),icu_hour_median=float(z.icu_hour.median()),reference_cases=len(ref),common_cases=len(shared),jaccard=len(shared)/union if union else np.nan,same_hour=int(shared.hr.eq(shared.hr_ref).sum()),absolute_hour_shift_mean=float((shared.hr-shared.hr_ref).abs().mean()),signed_hour_shift_median=float((shared.hr-shared.hr_ref).median())))
                    z['experiment']=exp;z['interval']=k;z['operator']=op;z['offset']=p
                    private_cohorts.append(z)
                for (pop,name),a in accum.items():
                    cnt=counts[(pop,name)];v=np.divide(a,cnt,out=np.full(len(c),np.nan),where=cnt>0)
                    lo,hi=ci(v);pv=phase_est[(pop,name)]
                    metrics.append(dict(experiment=exp,interval=k,operator=op,population=pop,metric=name,n_cases=int(np.isfinite(v).sum()),n_patients=int(c.loc[np.isfinite(v),'pid'].nunique()),phase_averaged_estimate=float(np.nanmean(v)),ci_low=lo,ci_high=hi,offset_min=float(np.nanmin(pv)),offset_max=float(np.nanmax(pv)),offsets=k))
                print(exp,k,op,'seconds',round(time.time()-start),flush=True)
    pd.DataFrame(metrics).to_csv(OUT/'fixed_population_metrics.csv',index=False)
    pd.DataFrame(phases).to_csv(OUT/'phase_specific_metrics.csv',index=False)
    pd.DataFrame(flows).to_csv(OUT/'reselected_cohort_metrics.csv',index=False)
    pd.DataFrame(transitions).to_csv(OUT/'exposure_transition_counts.csv',index=False)
    pd.concat(private_cohorts).to_pickle(PRIVATE/'reselected_cases.pkl')
    check['seconds']=time.time()-start
    pd.DataFrame([check]).to_csv(VALIDATION/'input_validation.csv',index=False)
    # Identity checks at one-minute resolution.
    m=pd.DataFrame(metrics)
    assert np.allclose(m.loc[(m.interval==1)&m.metric.eq('agreement'),'phase_averaged_estimate'],1)
    assert np.allclose(m.loc[(m.interval==1)&m.metric.str.endswith('paired_difference'),'phase_averaged_estimate'],0)
    sources=[V/'sic_candidate_signals_private.npy',V/'sic_candidates_private.pkl',BASE/'audited_reanalysis_v2/sicdb_cohort.pkl',BASE/'audited_revision_v4_20260916/sic_embedded_raw_selected.pkl',VALIDATION/'analysis_plan.md',Path(__file__)]
    manifest={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in sources}
    (PRIVATE/'source_hashes.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    (VALIDATION/'run_metadata.json').write_text(json.dumps(dict(seed=SEED,bootstrap_resamples=1000,numpy=np.__version__,pandas=pd.__version__,scenarios_per_experiment=333,inputs=check,checks='passed'),indent=2),encoding='utf-8')
    print('DONE',check,flush=True)

if __name__=='__main__':main()
