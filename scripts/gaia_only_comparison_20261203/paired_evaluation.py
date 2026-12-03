"""Paired metrics on the registered identities, with independent reference channels."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from photdis_advisor_statistics import (chosen_refs,field_tables,evaluate,compare_pair,
                   summarize,phase_group,normal_log_score)
from photdis_closeout_common import block_draws,quantile,ess,read
from unified_sample_production import histogram_cdf
from project_tiles import OUT,PHY,require_compute,sha,save_json
from models import CFG
from results import physical
from physics import NAMES
import truncation

NEW=tuple(CFG['model_pool_schema'])
TAB=OUT/'tables'
AD=PHY.parent/'advisor_comparison_20261201'


def table(role,name,rows):
    pd.DataFrame(rows).to_csv(TAB/f'{role}_{name}.csv.gz',index=False)


def load(role,p,name,phys=None):
    if name in NAMES and phys is not None:
        j=NAMES.index(name);n=len(p['ls_id'])
        return dict(row=np.arange(n),mu=phys['mu'][:,j],mass=phys['mass'][:,j],
              mu_edges=np.broadcast_to(phys['edges'],(n,len(phys['edges']))),supported=np.ones(n,bool))
    if name=='production_C':
        from photdis_advisor_closeout import old_predictions
        return old_predictions(role,p)
    path=(AD if name=='CM' else OUT)/'predictions'/role/f'{name}.npz'
    rec=json.loads(path.with_suffix('.json').read_text())
    assert sha(path)==rec['sha256']
    z=read(path)
    if name in ('CM','production_C'):
        i=p['original_row'];np.testing.assert_array_equal(z['ls_id'][i],p['ls_id'])
        ok=z['supported'][i];ix=np.searchsorted(z['row'],i[ok])
        np.testing.assert_array_equal(z['row'][ix],i[ok])
        return dict(row=np.flatnonzero(ok),supported=ok,**{k:z[k][ix] for k in ('mu','mu_edges','mass')})
    np.testing.assert_array_equal(z['ls_id'],p['ls_id'])
    return z


def routed_pdf(p, optical, wise):
    """Pack two native histograms without resampling, padding only zero-mass end bins."""
    use_wise = p['w1'] & wise['supported']
    use_optical = ~use_wise & optical['supported']
    supported = use_wise | use_optical
    rows = np.flatnonzero(supported)
    width = max(optical['mass'].shape[1], wise['mass'].shape[1])
    edges = np.empty((len(rows), width + 1))
    mass = np.zeros((len(rows), width), dtype=np.float32)
    mu = np.empty((len(rows), 5))
    for mask, arm in ((use_optical, optical), (use_wise, wise)):
        ids = np.flatnonzero(mask)
        at = np.searchsorted(rows, ids)
        src = np.searchsorted(arm['row'], ids)
        np.testing.assert_array_equal(arm['row'][src], ids)
        bins = arm['mass'].shape[1]
        mass[at, :bins] = arm['mass'][src]
        e = arm['mu_edges'][src]
        edges[at, :bins+1] = e
        if bins < width:
            edges[at, bins+1:] = e[:, -1:] + (e[:, -1:] - e[:, -2:-1]) * np.arange(1, width-bins+1)
        mu[at] = arm['mu'][src]
    return dict(row=rows, supported=supported, mu=mu, mass=mass, mu_edges=edges)


def subgroup_stats(role,p,zs):
    groups=[]; r=p['common_observed_r']; gr=p['common_mag0'][:,0]-p['common_mag0'][:,1]
    snr=np.min(p['flux']*np.sqrt(p['flux_ivar']),axis=1)
    for name,z in zs.items():
        n=len(r);w=p['weight'];mu=np.full((n,5),np.nan);mu[z['row']]=z['mu']
        sections={'all':np.ones(n,bool),'north':p['north'],'south':~p['north'],'W1 qualified':p['w1'],'no W1':~p['w1']}
        for key,x,edges in [('r',r,[-np.inf,16,18,20,21,22,23]),('gr',gr,[-np.inf,0,.5,.8,1.4,2,np.inf]),
                            ('min_SNR',snr,[0,10,20,50,100,np.inf])]:
            for lo,hi in zip(edges[:-1],edges[1:]):sections[f'{key}:{lo}:{hi}']=(x>=lo)&(x<hi)
        for key,mask in sections.items():
            if not mask.any():continue
            ok=mask&z['supported']; ww=w[mask]
            rate=lambda field:np.average(field[mask],weights=ww)
            row=dict(role=role,model=name,domain=key,parent=mask.sum(),ess=ess(ww),supported=ok.sum(),
                    fraction=rate(z['supported']),W1_qualified=rate(p['w1']),weight_total=ww.sum())
            if 'asked' in z:
                row.update(requested=(z['asked']&mask).sum(),colour_supported=rate(z['colour_supported']),
                         joint_input_supported=rate(z['input_supported']),numerical_failure=rate(z['numerical_failure']),
                         g_boundary_requested_fraction=np.average(z['g_boundary'][mask&z['asked']],weights=w[mask&z['asked']]) if (mask&z['asked']).any() else None)
            if ok.any():
                row.update(width68=quantile(mu[ok,3]-mu[ok,1],w[ok],[.5])[0],mu50=quantile(mu[ok,2],w[ok],[.5])[0])
            groups.append(row)
    return groups


def field(role,p,zs):
    refs=chosen_refs(p,json.loads((AD/'roster/roster_receipt.json').read_text())['reference_offsets'])
    new_ref=np.column_stack((p['gaia_mu_new'],p['gaia_sigma_new']))
    refs['new_gaia']=new_ref
    overlaps=[]
    for lhs,lmask in [('Gaia10',np.isfinite(p['gaia_mu_new'])),('Gaia20',p['gaia_snr_new']>=20),
                      ('SpecDis',p['specdis_qualified']),('SPDist',p['spdist_qualified'])]:
        for rhs,rmask in [('Gaia10',np.isfinite(p['gaia_mu_new'])),('Gaia20',p['gaia_snr_new']>=20),
                          ('SpecDis',p['specdis_qualified']),('SPDist',p['spdist_qualified'])]:
            overlap=lmask&rmask
            overlaps.append(dict(channel=lhs,other=rhs,n=lmask.sum(),same_sources=overlap.sum(),
                                 weighted_intersection=p['weight'][overlap].sum(),ess=ess(p['weight'][overlap])))
    table(role,'channel_overlap',overlaps)
    if role=='development_fields':
        # The development parent requires a chosen reference. With a qualifying spectral reference
        # there is no geometric S/N truncation, so positive and negative parallaxes may be scored.
        p=dict(p,gaia_signed_quality=p['gaia_signed_quality'] & (p['specdis_qualified']|p['spdist_qualified']))
    met={}
    for name,z in zs.items():
        a,s,sh=evaluate(p,z,refs)
        met[name]=dict(score=a,parallax=s,shells=sh,supported=z['supported'])
    # Route by measured W1 quality and joint model support; preserve the complete optical denominator.
    base=met['Gaia-CM10']; extra=met['Gaia-W1CM10']; route=p['w1']&extra['supported']
    met['W1_route']=dict(supported=base['supported']|route,
        score={k:np.where(route[:,None],extra['score'][k],base['score'][k]) for k in refs},
        parallax=np.where(route[:,None],extra['parallax'],base['parallax']),shells=np.where(route[:,None],extra['shells'],base['shells']))
    truncated={name:truncation.scores(z,p,met[name]['parallax'][:,0]) for name,z in zs.items()}
    truncated['W1_route']=np.where(route,truncated['Gaia-W1CM10'],truncated['Gaia-CM10'])
    comparisons=[*CFG['contrasts'],('Gaia-CM10','production_C'),('W1_route','Gaia-CM10')]
    panels=[]; masks={}
    for cand,base in comparisons:
        mask=p['w1'] if 'Gaia-W' in cand else np.ones(len(route),bool)
        key=cand+'__'+base
        panels.append((base,cand,mask,key));masks[key]=mask
    rows,cells,decision=field_tables(p,refs,met,panels,include_cross=False,requested_masks=masks)
    labels,block,draw=block_draws(p['sky_block'])
    for base,cand,allow,key in panels:
        for sub,mask in [('10_to_20',(p['gaia_snr_new']>=10)&(p['gaia_snr_new']<20)),('ge20',p['gaia_snr_new']>=20)]:
            a,b=met[base],met[cand]
            result,*_=compare_pair(p,a['score']['new_gaia'],b['score']['new_gaia'],allow&a['supported']&b['supported'],mask,block,draw,requested=allow)
            result.update(truncation.comparison(truncated[base],truncated[cand],allow&mask,p,block,draw))
            rows.append(dict(base=base,candidate=cand,selection=key,reference='gaia_new',domain=sub,**result))
    # Signed residuals retain negative measurements and use the same paired denominators.
    obs=p['gaia_parallax_corrected']
    for row in rows:
        if row['reference']!='gaia_signed' or row['domain']!='all':continue
        left,right=met[row['base']]['parallax'],met[row['candidate']]['parallax']
        which=masks[row['selection']] & np.isfinite(left[:,0]+right[:,0])
        for prefix,arm in [('base',left),('candidate',right)]:
            if which.any():
                ww=p['weight'][which];pit=arm[which,1]
                row[prefix+'_pit_median']=quantile(pit,ww,[.5])[0]
                row[prefix+'_pit_low05']=np.average(pit<.05,weights=ww)
                row[prefix+'_pit_high95']=np.average(pit>.95,weights=ww)
                row['negative_weighted_fraction']=np.average(obs[which]<0,weights=ww)
    for d in decision:
        focus=[x for x in rows if x['selection']==d['selection'] and x['reference']=='chosen' and x['domain'] in ('ordinary_dwarf','faint_20_21')]
        good_cells=[x for x in cells if x['selection']==d['selection'] and x['global_cell']]
        adequate=(all(x['common_n']>=32 and x['blocks']>=2 for x in focus) and
                  any(x['population']=='dwarf' for x in good_cells) and any(x['magnitude']=='20–21' for x in good_cells))
        d['priority_layers_adequate']=adequate
        d['gate_status']='unresolved' if not adequate or not d.get('global_cells') else 'pass' if d['passed'] else 'fail'
    table(role,'field',rows);table(role,'cells',cells);save_json(TAB/f'{role}_decision.json',decision)
    # Compact same-star distance density and r/colour/population trends for the plate.
    src=[]; trends=[]; tails=[]
    for pair,(left,right) in enumerate((('Gaia-C10','Gaia-CM10'),('Gaia-CM10','Gaia-CM20'),('Gaia-Wopt10','Gaia-W1CM10'))):
        mask=met[left]['supported']&met[right]['supported']&np.isfinite(refs['chosen'][:,0])
        for name in (left,right):
            v=met[name]['score']['chosen'][mask];ref=refs['chosen'][mask,0];w=p['weight'][mask]
            d=10**((ref-10)/5); pred=d*(1+v[:,2]);edges=np.geomspace(.05,40,76)
            hist=np.histogram2d(d,pred,bins=(edges,edges),weights=w)[0]
            for i,j in zip(*np.where(hist>0)):src.append(dict(pair=pair,model=name,x0=edges[i],x1=edges[i+1],y0=edges[j],y1=edges[j+1],weight=hist[i,j]))
            for axis,x,edges2 in [('r',p['common_observed_r'],np.arange(12,21.01,.3)),('gr',p['common_mag0'][:,0]-p['common_mag0'][:,1],np.arange(-.5,2.61,.1)),('population',phase_group(p),np.arange(7)-.5),('distance',10**((refs['chosen'][:,0]-10)/5),np.geomspace(.05,40,35))]:
                x=x[mask]
                for lo,hi in zip(edges2[:-1],edges2[1:]):
                    keep=(x>=lo)&(x<hi)
                    if keep.any():
                        q=quantile(v[keep,2],w[keep],[.16,.5,.84])
                        trends.append(dict(pair=pair,model=name,axis=axis,low=lo,high=hi,n=keep.sum(),ess=ess(w[keep]),p16=q[0],p50=q[1],p84=q[2]))
    for base,cand,allow,key in panels:
        delta=met[cand]['score']['chosen'][:,0]-met[base]['score']['chosen'][:,0]
        valid=np.flatnonzero(np.isfinite(delta)&allow)
        ranked=valid[np.argsort(delta[valid])]
        influence=valid[np.argsort(delta[valid]*p['weight'][valid])]
        for i in np.unique(np.r_[ranked[:5],ranked[-5:],influence[:5],influence[-5:]]):
            tails.append(dict(base=base,candidate=cand,ls_id=p['ls_id'][i],delta_logscore=delta[i],
                   r=p['common_observed_r'][i],population=int(phase_group(p)[i]),reference_mu=refs['chosen'][i,0],weight=p['weight'][i]))
            for method in (base,cand):
                source=('Gaia-W1CM10' if route[i] else 'Gaia-CM10') if method=='W1_route' else method
                z=zs[source];j=np.flatnonzero(z['row']==i).item()
                val=met[method]['score']['chosen'][i]
                tails[-1].update({f'{method}_q025':z['mu'][j,0],f'{method}_q16':z['mu'][j,1],f'{method}_q50':z['mu'][j,2],
                                  f'{method}_q84':z['mu'][j,3],f'{method}_q975':z['mu'][j,4],
                                  f'{method}_window_mass':val[7],f'{method}_logscore':val[0]})
    table(role,'density',src);table(role,'trend',trends);table(role,'extremes',tails)


def clusters(role,p,zs):
    n=len(p['ls_id']);ref=p['mu'];sig=p['scale_common_sigma']
    metrics={}
    for name,z in zs.items():
        rows=z['row'];scores=np.full((n,8),np.nan);edges=z['mu_edges'];mass=z['mass']
        scores[rows]=np.c_[z['mu'][:,2]-ref[rows],histogram_cdf(edges,mass,ref[rows]+.5)-histogram_cdf(edges,mass,ref[rows]-.5),
                            normal_log_score(edges,mass,ref[rows],sig[rows]),
                            z['mu'][:,3]-z['mu'][:,1],z['mu'][:,4]-z['mu'][:,0],
                            (ref[rows]>=z['mu'][:,1])&(ref[rows]<=z['mu'][:,3]),
                            (ref[rows]>=z['mu'][:,0])&(ref[rows]<=z['mu'][:,4]),
                            np.expm1(np.log(10)*(z['mu'][:,2]-ref[rows])/5)]
        metrics[name]=scores
    tr=[];rows=[]
    for sys in np.unique(p['system']):
        r=p['common_observed_r'];w=p['weight']
        for cand,base in [*[(a,b) for a,b in CFG['contrasts'] if b!='CM'],('Gaia-CM10','CM'),
                          ('K','G'),('K_population_G_space','G'),('K','K_population_G_space'),('K','Gaia-CM10'),('W1_route','Gaia-CM10')]:
            a,b=metrics[base],metrics[cand]
            common=np.isfinite(a[:,2]+b[:,2])&(p['system']==sys)
            for lo,hi in ((-np.inf,21),(-np.inf,16),(16,18),(18,20),(20,21)):
                parent=(p['system']==sys)&(r>=lo)&(r<hi); idx=np.flatnonzero(common&parent)
                row=dict(system=sys,candidate=cand,base=base,low=lo,high=hi,parent=parent.sum(),common_n=len(idx),ess=ess(w[idx]))
                if len(idx):
                    x,y=a[idx],b[idx];wt=w[idx]
                    med=lambda v,ww:quantile(v,ww,[.5])[0]
                    row['blocks']=len(np.unique(p['sky_block'][idx]))
                    for prefix,values in [('base',x),('candidate',y)]:
                        row[prefix+'_sigma_rel']=1.4826*med(abs(values[:,7]-med(values[:,7],wt)),wt)
                        row[prefix+'_severe_tail']=np.average(abs(values[:,0])>1,weights=wt)
                        for col,k in [(3,'width68'),(4,'width95')]:row[prefix+'_'+k]=med(values[:,col],wt)
                        for col,k in [(5,'center68'),(6,'center95')]:row[prefix+'_'+k]=np.average(values[:,col],weights=wt)
                    ax,bx=med(x[:,0],wt),med(y[:,0],wt)
                    rng=np.random.default_rng(20261203);strata=np.digitize(r[idx],[16,18,20,20.5])
                    samples=np.concatenate([rng.choice(j,(384,len(j))) for c in np.unique(strata) for j in [np.flatnonzero(strata==c)]],axis=1)
                    shifts=rng.normal(0,sig[idx[0]],len(samples))
                    raw=np.array([[med(x[k,0],wt[k]),med(y[k,0],wt[k])] for k in samples])
                    single=np.abs(raw[:,0])-np.abs(raw[:,1]);both=np.abs(raw[:,0]-shifts)-np.abs(raw[:,1]-shifts)
                    row.update(base_bias=ax,candidate_bias=bx,bias_gain=abs(ax)-abs(bx),joint_low=np.quantile(both,.025),joint_high=np.quantile(both,.975),
                               members_low=np.quantile(single,.025),members_high=np.quantile(single,.975),base_window_mean=np.average(x[:,1],weights=wt),
                               candidate_window_mean=np.average(y[:,1],weights=wt),base_logscore=np.average(x[:,2],weights=wt),
                               candidate_logscore=np.average(y[:,2],weights=wt),score_delta=np.average(y[:,2]-x[:,2],weights=wt))
                rows.append(row)
        optical=('Gaia-C10','Gaia-CM10')
        physical_models=('G','K_population_G_space','K')
        both=(*optical,*physical_models)
        for frame,names in [('common',both),('physical_members',physical_models),('C10_supported',('Gaia-C10',))]:
            common_figure=np.logical_and.reduce([np.isfinite(metrics[name][:,2]) for name in names])
            for name in names:
                values=metrics[name]
                for lo in np.arange(12.,21.,.25):
                    parent=(p['system']==sys)&(r>=lo)&(r<lo+.25)
                    select=parent&common_figure
                    if select.any():
                        ww=w[select];q=quantile(values[select,0],ww,[.16,.5,.84])
                        tr.append(dict(system=sys,model=name,frame=frame,low=lo,high=lo+.25,parent=parent.sum(),
                                  n=select.sum(),ess=ess(ww),p16=q[0],p50=q[1],p84=q[2],
                                  window_mean=np.average(values[select,1],weights=ww)))
    table(role,'clusters',rows);table(role,'sequence',tr)


def run(role):
    require_compute();TAB.mkdir(exist_ok=True)
    p=read(OUT/'rosters'/f'{role}.npz')
    phys=None
    if role!='gaia_topup':
        original,phys=physical(role);np.testing.assert_array_equal(original['ls_id'],p['ls_id'])
    names=[*NEW,'G']
    if role.endswith('fields'):names+=['CM','production_C']
    if role.endswith('clusters'):names+=['CM','K','K_population_G_space']
    if role in ('faint','ELAIS-N1','E-COSMOS'):names+=['H']
    zs={name:load(role,p,name,phys) for name in names}
    if not role.endswith('fields'):
        zs['W1_route']=routed_pdf(p,zs['Gaia-CM10'],zs['Gaia-W1CM10'])
    receipt=json.loads((OUT/'pairs/complete.json').read_text())['roles'][role]
    assert receipt['roster']==sha(OUT/'rosters'/f'{role}.npz')
    masks=read(OUT/'pairs'/f'{role}.npz')
    for key,expected in masks.items():
        a,b=key.split('__')
        if a in zs and b in zs:
            requested=p['w1'] if a.startswith('Gaia-W') else np.ones(len(p['ls_id']),bool)
            np.testing.assert_array_equal(expected,np.flatnonzero(zs[a]['supported'] & zs[b]['supported'] & requested))
    table(role,'support',subgroup_stats(role,p,zs))
    if role.endswith('fields'): field(role,p,zs)
    elif role.endswith('clusters'):clusters(role,p,zs)
    elif role=='gaia_topup':
        ref=np.c_[p['gaia_mu_new'],p['gaia_sigma_new']]
        met={k:evaluate(p,z,{'geo':ref},signed=False)[0]['geo'] for k,z in zs.items()}
        _,block,draw=block_draws(p['sky_block']);rows=[]
        truncated={name:truncation.scores(z,p) for name,z in zs.items()}
        for cand,base in [pair for pair in CFG['contrasts'] if pair[1] in zs]:
            mask=zs[cand]['supported']&zs[base]['supported']
            vals,*_=compare_pair(p,met[base],met[cand],mask,np.ones(len(mask),bool),block,draw)
            vals.update(truncation.comparison(truncated[base],truncated[cand],mask,p,block,draw))
            rows.append(dict(candidate=cand,base=base,reference='geometry_10_20',**vals))
        table(role,'field',rows)
    else:
        rows=[]
        for cand,base in [*[(a,b) for a,b in CFG['contrasts'] if b!='CM'],('G','H'),('W1_route','Gaia-CM10')]:
            a,b=zs[cand],zs[base]
            for lo,hi in ((20,21),(21,22),(22,23),(21,23)):
                r=p['common_observed_r'];mask=(r>=lo)&(r<hi)
                ii=np.flatnonzero(mask&a['supported']&b['supported'])
                rec=dict(candidate=cand,base=base,r_low=lo,r_high=hi,parent=mask.sum(),common_n=len(ii),ess=ess(p['weight'][ii]),blocks=len(np.unique(p['sky_block'][ii])))
                if len(ii):
                    ia,ib=(np.searchsorted(z['row'],ii) for z in (a,b));wt=p['weight'][ii]
                    delta=a['mu'][ia,2]-b['mu'][ib,2]
                    da,db=(1-histogram_cdf(z['mu_edges'][j],z['mass'][j],np.full(len(j),10+5*np.log10(5.))) for z,j in ((a,ia),(b,ib)))
                    rec.update(median_delta_mu=quantile(delta,wt,[.5])[0],median_width_a=quantile(a['mu'][ia,3]-a['mu'][ia,1],wt,[.5])[0],
                               median_width_b=quantile(b['mu'][ib,3]-b['mu'][ib,1],wt,[.5])[0],
                               change_fraction=np.average((abs(delta)>=.5)|(abs(da-db)>=.20),weights=wt))
                rows.append(rec)
        table(role,'faint',rows)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('role');run(ap.parse_args().role)
