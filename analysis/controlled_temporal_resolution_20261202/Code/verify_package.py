"""Check the distributed aggregate package without access to patient data."""
from pathlib import Path
from hashlib import sha256
import ast
import importlib.util
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def main():
    manifest = json.loads((ROOT/'sha256_manifest.json').read_text(encoding='utf-8'))
    for name, expected in manifest.items():
        path = (ROOT/name).resolve()
        assert path.is_relative_to(ROOT.resolve()) and path.is_file(), name
        assert sha256(path.read_bytes()).hexdigest() == expected, name
    for p in (ROOT/'Code').glob('*.py'):
        ast.parse(p.read_text(encoding='utf-8-sig'), filename=p.name)
    spec=importlib.util.spec_from_file_location('resolution_analysis', ROOT/'Code/run_analysis.py')
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert np.array_equal(module.classify(np.array([60.,60.,60.,60.,np.nan]),np.array([50.,55.,65.,66.,50.])),[1,0,0,2,3])
    x=np.array([[10.,np.nan,20.],[np.nan,np.nan,np.nan]])
    assert module.summary(x,'last')[0]==20 and np.isnan(module.summary(x,'last')[1])
    m=pd.read_csv(ROOT/'Data/fixed_population_metrics.csv')
    t=pd.read_csv(ROOT/'Data/exposure_transition_counts.csv')
    co=pd.read_csv(ROOT/'Data/reselected_cohort_metrics.csv')
    phases=pd.read_csv(ROOT/'Data/phase_specific_metrics.csv')
    assert len(co)==666
    assert (t.groupby(['experiment','interval','operator','offset','population']).n.sum().groupby(level='population').nunique()==1).all()
    assert (m.ci_low<=m.phase_averaged_estimate+1e-12).all()
    assert (m.ci_high>=m.phase_averaged_estimate-1e-12).all()
    for op in ['last','median']:
        a=co[(co.experiment=='thinning')&(co.interval==60)&(co.operator=='mean')].sort_values('offset')
        b=co[(co.experiment=='thinning')&(co.interval==60)&(co.operator==op)].sort_values('offset')
        assert np.array_equal(a.selected_cases,b.selected_cases) and np.array_equal(a.reductions,b.reductions)
    den=pd.read_csv(ROOT/'Tables/classification_denominators.csv')
    for row in den.itertuples():
        z=t[(t.experiment==row.experiment)&(t.interval==row.interval)&(t.operator=='mean')&(t.population=='dense')]
        ref=z[z.reference_class.eq(1)].groupby('offset').n.sum()
        assert ref.nunique()==1 and ref.iloc[0]==row.reference_reductions
        full=100*z[z.reference_class.eq(1)&z.observed_class.eq(1)].n.sum()/(row.interval*row.reference_reductions)
        assert np.isclose(full,row.full_reference_retention_percent,atol=1e-10)
    audit=pd.read_csv(ROOT/'Audit/trailing_last_valid_offset_audit.csv')
    assert len(audit)==60 and set(audit.offset)==set(range(60))
    assert audit.iloc[0].retained==234 and audit.iloc[0].conditional_retention==1
    for row in audit.itertuples():
        z=phases[(phases.experiment=='trailing_aggregation')&(phases.interval==60)&(phases.operator=='last')&(phases.population=='dense')&(phases.metric=='reduction_retention')&(phases.offset==row.offset)].iloc[0]
        assert int(z.n)==row.classifiable_reference_reductions
        assert np.isclose(z.estimate,row.conditional_retention,atol=1e-12)
    reported=m[(m.experiment=='trailing_aggregation')&(m.interval==60)&(m.operator=='last')&(m.population=='dense')&(m.metric=='reduction_retention')].iloc[0]
    recorded=json.loads((ROOT/'Audit/trailing_last_valid_audit.json').read_text(encoding='utf-8'))
    assert np.isclose(100*reported.phase_averaged_estimate,recorded['case_averaged_conditional_retention_percent'])
    print(json.dumps({'manifest_files_verified':len(manifest),'aggregate_consistency':'passed','offset_audit_rows':60,'numerical_helpers':'passed','patient_data_required':False}))


if __name__=='__main__':
    main()
