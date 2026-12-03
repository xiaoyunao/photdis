"""Evaluate the magnitude switch on a reproducible subsample of two probability frames."""
import json
import numpy as np
import pandas as pd
import joblib
from mixed_common import roster,require_compute,digest,sha,take,read
from photdis_advisor_models import receipt_read,ir_input
from photdis.unified_qrf import forecast
from photdis.stage1 import hash_ids
from photdis_closeout_common import quantile,ess
from unified_sample_production import load_freeze,histogram_cdf
from field_final import C,TAB,AD,routed

def apply(model,p,transform,draws,rows,wise=False):
    q=take(p,rows)
    a=forecast(model,*(q[k] for k in ('flux','flux_ivar','mw_transmission','identity','north')),
               *transform,draws=draws,wise=ir_input(model.feature_schema,q) if wise else None)
    out={k:a[k] for k in ('mu','mass','mu_edges')}
    out['row']=rows[a['rows']];out['supported']=np.isin(np.arange(len(p['ls_id'])),out['row'])
    return out

def run():
    require_compute();TAB.mkdir(exist_ok=True,parents=True)
    baseline,trans,binding=load_freeze()
    path=AD/'models/W-C1.joblib'
    assert sha(path)==json.loads(path.with_suffix('.json').read_text())['model_sha256']
    infrared=joblib.load(path);p0,_=receipt_read(AD,'coverage')
    cov=read(AD/'predictions/coverage/W-C1.npz')
    np.testing.assert_array_equal(cov['ls_id'],p0['ls_id'])
    p0['weight']=p0['coverage_weight'];p0['cached_wise']=cov['supported']
    rows=[];src=[]
    for lo,hi in zip([20.5,20.75,20.9,21,21.1,21.25],[20.75,20.9,21,21.1,21.25,21.5]):
        original=p0 if lo<21 else roster('faint')
        choose=np.flatnonzero((original['common_observed_r']>=lo)&(original['common_observed_r']<hi))
        rank=hash_ids(original['ls_id'][choose].astype('u8')+20261203)
        ids=choose[np.argsort(rank)[:384]];p=take(original,ids)
        assert (p['TYPE']==b'PSF').all()
        w=p['weight']*len(choose)/len(ids)
        a=apply(baseline,p,trans,binding['draws'],np.arange(len(ids)))
        if lo<21:
            b=apply(infrared,p,trans,128,np.flatnonzero(p['q12']),True)
            np.testing.assert_array_equal(p['cached_wise'],b['supported'])
            z,sw=routed(p,a,b)
        else:z=a;sw=np.zeros(len(ids),bool)
        ok=a['supported']&z['supported'];idx=np.flatnonzero(ok)
        def vectors(arm):
            j=np.searchsorted(arm['row'],idx)
            return arm['mu'][j,2],1-histogram_cdf(arm['mu_edges'][j],arm['mass'][j],10+5*np.log10(5.))
        mu,far=vectors(a);mu2,far2=vectors(z);diff=mu2-mu;dp=far2-far
        for group,g in [('all',np.ones(len(idx),bool)),('switched',sw[idx])]:
            line=dict(low=lo,high=hi,group=group,frame_n=len(choose),drawn=len(ids),both=int(g.sum()),routed=int(sw.sum()),switch_fraction=np.average(sw,weights=w),fraction_cut_eligible=float(lo<21),identity=digest(p['ls_id'][idx[g]]))
            if g.any():
                wt=w[idx[g]];line.update(ess=ess(wt),weighted_dmu=np.average(diff[g],weights=wt),median_dmu=quantile(diff[g],wt,[.5])[0],weighted_change_p_far=np.average(dp[g],weights=wt),large_shift=np.average(abs(diff[g])>=.5,weights=wt))
            rows.append(line)
        src.extend(dict(ls_id=p['ls_id'][j],r=p['common_observed_r'][j],weight=w[j],switched=sw[j],delta_mu=diff[k],delta_p_far=dp[k]) for k,j in enumerate(idx))
    pd.DataFrame(rows).to_csv(TAB/'route_and_boundary.csv',index=False)
    pd.DataFrame(src).to_csv(TAB/'boundary_pairs.csv.gz',index=False)
if __name__=='__main__':run()
