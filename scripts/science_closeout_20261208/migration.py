"""Compare the reference-conditioned forward and reverse responses of final A."""
import numpy as np
import pandas as pd
from scipy.special import ndtr

from final_catalogue_population import LABELS, SCENARIOS
from mixed_common import atomic_npz, read, require_compute, save_json, sha
from photdis_closeout_common import block_draws, ess, interval
from photdis_final_v2_population import rows, proportions
from prepare import FROZEN, ROOT, doc
from unified_sample_population import GROUPS, MIGRATE, phase_group, scenario_tilt
from unified_sample_production import DISTANCE_EDGES, MU_CUTS

TAB=ROOT/'tables'


def targets(g,ref,pdf):
    for i,label in enumerate(GROUPS):
        a=(g==i)*ref[:,1]
        yield label+'_reference_5_10_assigned_below_2', a*pdf[:,0],a
        a=(g==i)*ref[:,0]
        yield label+'_reference_below_2_assigned_5_10', a*pdf[:,1],a
    yield 'assigned_5_10_from_reference_5_10',pdf[:,1]*ref[:,1],pdf[:,1]
    yield 'assigned_5_10_from_reference_below_2',pdf[:,1]*ref[:,0],pdf[:,1]


def measures(group,mu,sigma,pdf):
    edges=10+5*np.log10([2,5,10])
    c=ndtr((edges[None,:]-mu[:,None])/sigma[:,None])
    ref=np.column_stack((c[:,0],c[:,2]-c[:,1]))
    pred=np.column_stack((pdf[:,:3].sum(1),pdf[:,4]))
    tags,numerator,denominator=zip(*targets(group,ref,pred))
    return tags,np.stack(numerator,axis=1),np.stack(denominator,axis=1)


def run():
    require_compute()
    p=read(ROOT/'reference.npz')
    z=read(ROOT/'reference_summary.npz')
    np.testing.assert_array_equal(p['ls_id'],z['ls_id'])
    scale=doc(FROZEN/'training/scales.json')
    calibration=FROZEN.parent/'photdis_final_v2/population/calibration_draws.npz'
    draws=read(calibration,['additive_mu','names'])
    np.testing.assert_array_equal(draws['names'],['specdis','spdist'])
    old=read(FROZEN/'population/migration.npz',['definitions'])
    points=np.full(len(p['ls_id']),MIGRATE-1,dtype=int)
    points[z['row']]=np.searchsorted(MU_CUTS,z['mu'][z['row']],side='right')-1
    pdf=np.eye(MIGRATE)[points]
    pdf[z['row'],:MIGRATE-1]=z['pdf_layer']
    group=phase_group(p)
    records=[]
    matrices=dict(layers=DISTANCE_EDGES,population=np.array(GROUPS),definitions=old['definitions'])
    for k,name in enumerate(('specdis','spdist')):
        choose=p[name+'_qualified']&np.isfinite(p[name+'_mu'])&(p[name+'_sigma_mu']>0)
        current=pdf[choose]
        g=group[choose]
        b=p['weight'][choose]
        anchor=p[name+'_mu'][choose]
        sigma=p[name+'_sigma_mu'][choose]
        centre=scale['offset_mu'][name]
        blocks,ix,resample=block_draws(p['sky_block'][choose])
        selection=[ix==i for i in range(len(blocks))]
        args={key:p[col][choose] for key,col in [('RA','RA'),('DEC','DEC'),('rvs_feh','feh'),('rvs_feh_err','feh_error')]}
        args['r0']=p['common_mag0'][choose,1]
        pop=np.where(g==3,LABELS.index('giant'),-1)
        for scenario in SCENARIOS:
            mu,_,_,w,_,_,_,_,mat=rows(selection,g,anchor,sigma,points[choose],current,b,args,pop,scenario,centre)
            tag=f'{name}_{scenario}'
            joint=mat.sum(axis=0)
            matrices[tag]=joint
            matrices[tag+'_forward']=proportions(joint,joint.sum(axis=-1,keepdims=True))
            matrices[tag+'_reverse']=proportions(joint,joint.sum(axis=(-3,-2),keepdims=True))
            tags,num,den=measures(g,mu,sigma,current)
            nn=w@num
            dd=w@den
            fixed=proportions(nn,dd)
            ndraw=[]
            offset_only=[]
            for i,delta in enumerate(draws['additive_mu'][:,k]):
                shifted=anchor+delta
                tilt,_=scenario_tilt(args,10**((shifted-10)/5),pop,scenario)
                _,a,d=measures(g,shifted,sigma,current)
                ww=b*tilt
                multiplicity=ww*resample[i,ix]
                ndraw.append(proportions(multiplicity@a,multiplicity@d))
                offset_only.append(proportions(ww@a,ww@d))
            ndraw=np.asarray(ndraw)
            offset_only=np.asarray(offset_only)
            for i,label in enumerate(tags):
                lo,hi=interval(ndraw[:,i])
                slo,shi=interval(offset_only[:,i])
                records.append(dict(reference=name,scenario=scenario,response=label,n=int((den[:,i]>0).sum()),
                    estimate=fixed[i],lo=lo,hi=hi,scale_only_lo=slo,scale_only_hi=shi,
                    weighted_numerator=nn[i],weighted_denominator=dd[i],ess=ess(w*den[:,i]),
                    blocks=len(np.unique(ix[den[:,i]>0]))))
        print(name,'responses completed',flush=True)
    pd.DataFrame(records).to_csv(TAB/'distance_selection_response.csv',index=False)
    atomic_npz(TAB/'distance_selection_matrices.npz',**matrices)
    save_json(TAB/'migration_receipt.json',dict(draws=384,source_scale_draws=sha(calibration),
              reference_scale=sha(FROZEN/'training/scales.json'),frame=sha(ROOT/'reference.npz'),
              meaning='Spectroscopic reference probabilities and fixed final-A distance PDFs; weights alter composition.'))


if __name__=='__main__':
    run()
