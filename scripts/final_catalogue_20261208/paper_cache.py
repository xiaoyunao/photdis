"""Recover manuscript plot inputs from frozen training, validation and physics."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from catalogue import PLOT_ABS,PLOT_GR,PLOT_R
from final_a import context,model_binding
from mixed_common import atomic_npz,digest,read,require_compute,save_json,sha,take
from photdis_closeout_common import RESULT as OLDER,quantile
from prepare import DEC3,FROZEN,ROOT,checked,doc
from prior_response import SCENARIOS,scenarios
from systems_closeout import seam


def information(out):
    fitpath=DEC3/'inputs/representative.npz'
    receipt=doc(DEC3/'inputs/receipt.json')['training']
    fit=checked(fitpath,receipt['sha256'])
    assert (fit['TYPE']==b'PSF').all()
    selected={'A_grz':fit['optical20'],'A_grzW1':fit['optical20']&fit['use_w1']}
    arm={}
    for name,m in selected.items():
        spec=doc(DEC3/'models'/f'{name}.json')
        assert spec['weights']==digest(fit['reference_weight'][m]) and spec['input']==receipt['sha256']
        assert spec['identity']==digest(fit['identity'][m]) and spec['n']==m.sum()
        t=take(fit,m)
        arm[name]=dict(gr=t['common_mag0'][:,0]-t['common_mag0'][:,1],
                    Mg=t['common_mag0'][:,0]-t['label_mu'],weight=t['reference_weight'])
    x=checked(ROOT/'reference.npz',doc(ROOT/'inputs.json')['reference']['sha256'])
    assert (x['TYPE']==b'PSF').all()
    ref=x['gaia_geometry_quality']|x['specdis_qualified']|x['spdist_qualified']
    r=x['common_observed_r'][ref]
    gr=x['common_mag0'][ref,0]-x['common_mag0'][ref,1]
    ref_w=x['weight'][ref]
    ref_grid=np.histogram2d(r,gr,bins=(PLOT_R,PLOT_GR))[0]
    ref_ipw=np.histogram2d(r,gr,bins=(PLOT_R,PLOT_GR),weights=ref_w)[0]
    joined=dict(ref_count=ref_grid,ref_weight=ref_ipw,reference_n=ref.sum(),reference_weight=ref_w.sum())
    for name,a in arm.items():
        hist=lambda w:np.histogram2d(a['gr'],a['Mg'],bins=(PLOT_GR,PLOT_ABS),weights=w)[0]
        joined.update({name+'_count':hist(None),name+'_weight':hist(a['weight']),
                       name+'_total_n':len(a['weight']),name+'_weight_total':a['weight'].sum()})
    atomic_npz(out/'information_reference_training.npz',**joined)
    save_json(out/'information_sources.json',dict(training_sha=receipt['sha256'],
        reference_sha=doc(ROOT/'inputs.json')['reference']['sha256'],
        train_ipw='inverse inclusion probability of representative training source',
        ref_ipw='inverse inclusion probability of source in fixed reference frame, with qualifying reference',
        model=model_binding()))


def hsc(out):
    provenance={}
    for field in ('ELAIS-N1','E-COSMOS'):
        compact=OLDER/'deep'/f'{field}_figure_inputs.npz'
        rawpath=FROZEN/'deep'/field/'matched.npz'
        a=read(compact,('r','standardized','global_label','extra_colours'))
        expected=doc(rawpath.with_name('complete.json'))['products'][rawpath.name]
        assert sha(rawpath)==expected
        raw=read(rawpath,('TYPE','common_observed_r','bands','deep_flux_microjy','deep_quality'))
        assert (raw['TYPE']==b'PSF').all()
        np.testing.assert_array_equal(a['r'],raw['common_observed_r'])
        band=[raw['bands'].tolist().index(k) for k in ('HSC-G','HSC-I','MegaCam-u')]
        f=raw['deep_flux_microjy'][:,band]
        with np.errstate(divide='ignore',invalid='ignore'):
            g,i,u=np.where(raw['deep_quality'][:,band]&(f>0),-2.5*np.log10(f),np.nan).T
        cols=np.column_stack((g-i,u-g))
        np.testing.assert_allclose(cols[:,1],a['extra_colours'][:,0],atol=1e-12,equal_nan=True)
        atomic_npz(out/f'{field}_photometry.npz',r=a['r'],sigma_residual=a['standardized'][:,0],
                   colour=cols,morphology_class=a['global_label'])
        provenance[field]=dict(raw_sha=sha(rawpath),archived_input_sha=sha(compact))
    save_json(out/'hsc_sources.json',provenance)


def conditional_quantile(pdf,edges):
    mass=np.asarray(pdf,float)
    return np.interp(.5,np.r_[0,np.cumsum(mass)/mass.sum()],edges) if mass.sum()>0 else np.nan


def physics(out):
    source=ROOT/'tables/prior_source_response.csv.gz'
    t=pd.read_csv(source)
    w=t.weight.to_numpy()
    gravity=('high_gravity','low_gravity','intermediate')
    p0=t[[f'P0_prob_{k}' for k in gravity]].to_numpy()
    pop=t[[f'Ppop_prob_{k}' for k in gravity]].to_numpy()
    d=np.abs(pop-p0)
    event={'Ppop abs low-gravity probability change >=0.20':d[:,1]>=.2,
           'Ppop abs any gravity-branch probability change >=0.20':d.max(1)>=.2,
           'Ppop dominant gravity branch changes':np.argmax(p0,axis=1)!=np.argmax(pop,axis=1)}
    stats=[dict(statistic=k,n=len(v),n_event=int(v.sum()),weighted_event=w@v,
                weighted_fraction=np.average(v,weights=w),weight_sum=w.sum(),effective_n=w.sum()**2/(w@w))
           for k,v in event.items()]
    pd.DataFrame(stats).to_csv(out/'prior_branch_changes.csv',index=False)
    delta=np.abs(t.Ppop_mu50.to_numpy()-t.P0_mu50.to_numpy())
    candidate=np.flatnonzero((delta>=.5)&(p0[:,0]>=.8)&(pop[:,0]>=.8))
    med=quantile(delta[candidate],w[candidate],[.5])[0]
    j=candidate[np.lexsort((t.ls_id.to_numpy()[candidate],np.abs(delta[candidate]-med)))[0]]
    old=read(ROOT/'tables/prior_examples.npz')
    first=int(old['ls_id'][0])
    assert old['gr'][0]<.8 and old['use_w1'][0]
    blue=np.flatnonzero(t.ls_id.to_numpy()==first).item()
    ids=t.ls_id.to_numpy()[[j,blue]]
    joint=[]
    kernels=ROOT/'prior_integrals'
    receipt=doc(kernels/'complete.json')
    for source_id in ids:
        for p in receipt['parts']:
            blob=checked(kernels/f"{p['ordinal']:04}.npz",p['sha256'])
            rows=np.flatnonzero(blob['ls_id']==source_id)
            if len(rows):
                joint.append((dict(row=rows.item(),source_sha=p['sha256'],ordinal=p['ordinal']),scenarios(blob['joint'][rows.item()].astype(float))))
                break
        else:
            raise ValueError(f'Missing physical integral for {source_id}')
    edges=old['edges']
    block=np.stack([value for _,value in joint])
    np.testing.assert_allclose(block[1].sum(axis=1),old['pdf'][0],atol=1e-12)
    np.testing.assert_allclose(block.sum((2,3)),1,atol=1e-12)
    refs=checked(ROOT/'reference.npz',doc(ROOT/'inputs.json')['reference']['sha256'])
    has_id=np.isin(ids,refs['ls_id'])
    ref_mu=np.full(2,np.nan)
    ref_sigma=ref_mu.copy()
    if has_id.any():
        from unified_sample_training_pool import selected_labels
        from inputs import match
        _,mu,sigma=selected_labels(refs,doc(FROZEN/'training/scales.json')['offset_mu'])
        hits=match(refs['ls_id'],ids[has_id])
        ref_mu[has_id]=mu[hits]
        ref_sigma[has_id]=sigma[hits]
    details=[]
    for n,k in enumerate((j,blue)):
        for i,scenario in enumerate(SCENARIOS):
            row=t.iloc[k]
            vals=dict(example=('same high-gravity branch','blue W1 branch exchange')[n],ls_id=int(ids[n]),
                      r=row.r,gr=row.gr,w1=bool(row.use_w1),scenario=scenario,mu50=row[f'{scenario}_mu50'],
                      mu50_high_gravity=conditional_quantile(block[n,i,0],edges),
                      p_high_gravity=block[n,i,0].sum(),p_low_gravity=block[n,i,1].sum(),
                      p_intermediate=block[n,i,2].sum(),independent_reference_mu=ref_mu[n],
                      independent_reference_sigma=ref_sigma[n])
            details.append(vals)
    pd.DataFrame(details).to_csv(out/'prior_examples.csv',index=False)
    atomic_npz(out/'prior_examples.npz',ls_id=ids,r=t.r.to_numpy()[[j,blue]], gr=t.gr.to_numpy()[[j,blue]],
               use_w1=t.use_w1.to_numpy()[[j,blue]],edges=edges,pdf=block.sum(axis=2),branch=block.sum(axis=3),
               ref_mu=ref_mu,ref_sigma=ref_sigma)
    save_json(out/'prior_example_sources.json',dict(ids=ids,kernels=[a for a,_ in joint],
             weights_source=sha(source),same_branch_candidate_n=len(candidate),median_absolute_shift=med,
             criterion='Both high-gravity probabilities >=0.8 and absolute depth modulus shift >=0.5 mag; '
                       'closest to design-weighted median absolute shift, then ascending LS_ID',
             archived_blue_input=sha(ROOT/'tables/prior_examples.npz')))


def main():
    require_compute()
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=True,parents=True)
    information(out)
    hsc(out)
    older_seam=OLDER/'seam/seam_figure_inputs.npz'
    optical=read(older_seam,('phot_r','phot_colour','phot_delta'))
    assert len(optical['phot_r'])==121462
    atomic_npz(out/'seam_photometry_archive.npz',**optical)

    physics(out)
    seam(context(),int(sys.argv[2]),figure_cache=out/'final_seam_pairs.npz')


if __name__=='__main__':
    main()
