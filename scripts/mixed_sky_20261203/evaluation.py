"""Same-source field, cluster, stream and depth comparisons with native histograms."""
import sys,itertools
import pandas as pd
import numpy as np
from mixed_common import *
from paired_evaluation import load,routed_pdf,AD,truncation,physical
from photdis_advisor_statistics import (chosen_refs,evaluate,field_tables,compare_pair,phase_group,paired_delta,normal_log_score,summarize)
from photdis_closeout_common import ess,quantile,block_draws,interval
from unified_sample_production import histogram_cdf

OPT=['Gaia-C10','Gaia-CM10',*BASES]
SCOPES={'cache':[('Gaia-C10','production_C'),('W1_route','production_C')],
        'factor':[('Mix-C10','Gaia-C10'),('Mix-CM10','Gaia-CM10'),('Mix-CM10','Mix-C10'),('Gaia-CM10','Gaia-C10'),('Mix-C10','production_C'),('Mix-CM10','production_C'),('Mix-CM10','CM'),('Mix-CM10','G'),('Mix-CM10','H')],
        'sky':[(SKY[0],'Gaia-CM10'),(SKY[1],'Mix-CM10'),(SKY[1],'G'),(SKY[1],'H')]}
SCOPES['auxiliary']=json.loads(Path(__file__).with_name('auxiliary.json').read_text())['pairs']
def write(role,stage,name,rows):
    pd.DataFrame(rows).to_csv(TAB/f'{stage}_{role}_{name}.csv.gz',index=False)

def production(p):
    parts=[]
    for key in np.unique(p['partition']):
        ix=np.flatnonzero(p['partition']==key);root=S/'production/production'/key
        state=read(root/'states.npz',['ls_id','state','TYPE','mu_quantiles'])
        i=np.argsort(state['ls_id']);q=np.searchsorted(state['ls_id'][i],p['ls_id'][ix]);q=i[q]
        np.testing.assert_array_equal(state['ls_id'][q],p['ls_id'][ix]);assert (state['TYPE'][q]==b'PSF').all()
        ok=state['state'][q]>0;ix=ix[ok];q=q[ok]
        if not len(q):continue
        z=read(root/'histograms.npz',['row','ls_id','TYPE','mu_left','mass','bin_width']);j=np.searchsorted(z['row'],q)
        np.testing.assert_array_equal(z['ls_id'][j],p['ls_id'][ix]);assert (z['TYPE'][j]==b'PSF').all()
        parts.append((ix,state['mu_quantiles'][q],z['mass'][j],z['mu_left'][j,None]+float(z['bin_width'])*np.arange(z['mass'].shape[1]+1)))
    arrays=[np.concatenate(a) for a in zip(*parts)];k=np.argsort(arrays[0]);row,mu,mass,edges=[v[k] for v in arrays]
    return dict(row=row,supported=np.isin(np.arange(len(p['ls_id'])),row),mu=mu,mass=mass,mu_edges=edges)

def arms(role,p,names):
    z={};phys=None
    if {'G','H'}&set(names):
        t,phys=physical(role);np.testing.assert_array_equal(t['ls_id'],p['ls_id'])
    for name in names:
        if name in BASES+SKY or role=='GD-1' and name in OPT:
            path=ROOT/'predictions'/role/f'{name}.npz'
            assert sha(path)==json.loads(path.with_suffix('.json').read_text())['sha256']
            a=read(path);np.testing.assert_array_equal(a['ls_id'],p['ls_id'])
        elif name=='production_C' and not role.endswith('fields'):a=production(p)
        elif name=='W1_route':a=routed_pdf(p,load(role,p,'Gaia-CM10'),load(role,p,'Gaia-W1CM10'))
        else:a=load(role,p,name,phys)
        order=np.argsort(a['row']);a={**a,**{k:a[k][order] for k in ['row','mu','mass','mu_edges']}}
        np.testing.assert_array_equal(a['row'],np.flatnonzero(a['supported']))
        np.testing.assert_allclose(a['mass'].sum(1),1,atol=2e-6)
        z[name]=a
    return z
def supports(role,p,z,stage):
    rows=[];w=p['weight'];m=p['common_observed_r']
    for name,a in z.items():
        for label,mask in [('all',m<np.inf),('20-21',(m>=20)&(m<21)),('21-23',m>=21)]:
            i=a['row'];sel=mask[i];ri=i[sel]
            row=dict(model=name,domain=label,parent=mask.sum(),supported=sel.sum(),ess=ess(w[ri]),blocks=len(np.unique(p['sky_block'][ri])))
            if mask.any():row['weighted_support']=np.average(a['supported'][mask],weights=w[mask])
            if sel.any():row['width68']=quantile((a['mu'][:,3]-a['mu'][:,1])[sel],w[ri],[.5])[0]
            rows.append(row)
    write(role,stage,'supports',rows)

def individual_scores(role,stage,p,metrics):
    allmask=np.ones(len(p['ls_id']),bool)
    individual=[]
    for name,arm in metrics.items():
        for ref in ['chosen','new_gaia','specdis','spdist']:
            values=arm['score'][ref]
            for key,which in [('all',allmask),('ordinary_dwarf',phase_group(p)==0),('metal_poor_dwarf',phase_group(p)==1),('giant',phase_group(p)==3),('20-21',p['common_observed_r']>=20)]:
                ix=which&arm['supported']&np.isfinite(values[:,0]);w=p['weight'][ix]
                individual.append(dict(model=name,reference=ref,domain=key,n=ix.sum(),ess=ess(w),blocks=len(np.unique(p['sky_block'][ix])),**summarize(values[ix],w)))
    write(role,stage,'individual',individual)

def field(role,p,z,stage,pairs,absolute_only=False):
    if role=='development_fields':p=dict(p,gaia_signed_quality=p['gaia_signed_quality']&(p['specdis_qualified']|p['spdist_qualified']))
    refs=chosen_refs(p,json.loads((AD/'roster/roster_receipt.json').read_text())['reference_offsets'])
    refs['new_gaia']=np.c_[p['gaia_mu_new'],p['gaia_sigma_new']]
    metrics={};trunc={};allmask=np.ones(len(p['ls_id']),bool)
    for key,a in z.items():
        score,parallax,shells=evaluate(p,a,refs)
        metrics[key]=dict(score=score,parallax=parallax,shells=shells,supported=a['supported'])
        trunc[key]=truncation.scores(a,p,parallax[:,0])
    individual_scores(role,stage,p,metrics)
    if absolute_only:return
    panel=[(b,a,allmask,a+'__'+b) for a,b in pairs]
    if stage in ('cache','factor'):
        four=OLD if stage=='cache' else OPT;common=np.logical_and.reduce([z[k]['supported'] for k in four])
        panel.extend((b,a,common,'four_'+a+'__'+b) for b,a in itertools.combinations(four,2))
    rows,cells,dec=field_tables(p,refs,metrics,panel,include_cross=False,requested_masks={k:mask for _,_,mask,k in panel})
    ids={};dist=[];bs=[];_,block,draws=block_draws(p['sky_block']);weights=p['weight']
    for base,cand,allowed,tag in panel:
        ok=allowed&z[cand]['supported']&z[base]['supported']
        ids[tag]=np.flatnonzero(ok)
        for domain,mask in [('10_to_20',(p['gaia_snr_new']>=10)&(p['gaia_snr_new']<20)),('ge20',p['gaia_snr_new']>=20)]:
            res,*_=compare_pair(p,metrics[base]['score']['new_gaia'],metrics[cand]['score']['new_gaia'],ok,mask,block,draws)
            res.update(truncation.comparison(trunc[base],trunc[cand],ok&mask,p,block,draws))
            rows.append(dict(base=base,candidate=cand,selection=tag,reference='new_gaia',domain=domain,**res))
        chosen=ok&(p['chosen']>=0)
        dist.append(dict(pair=tag,parent=len(ok),base_supported=z[base]['supported'].sum(),candidate_supported=z[cand]['supported'].sum(),common_n=ok.sum(),chosen=chosen.sum(),ess=ess(weights[ok]),blocks=len(np.unique(block[ok])),ls_id=digest(p['ls_id'][ok]),weight=digest(weights[ok])))
        if stage=='sky' and not (base in ('G','H')):
            a=metrics[base]['score']['chosen'];b=metrics[cand]['score']['chosen']
            for sk in np.unique(p['sky_block'][chosen]):
                mask=chosen&(p['sky_block']==sk);w=weights[mask]
                bs.append(dict(pair=tag,block=sk,n=mask.sum(),ess=ess(w),north=np.average(p['north'][mask],weights=w),median_min_snr=quantile((p['flux']*np.sqrt(p['flux_ivar'])).min(1)[mask],w,[.5])[0],gaia10=np.average(p['gaia_snr_new'][mask]>=10,weights=w),spec_fraction=np.average(p['chosen'][mask]>0,weights=w),gain=np.average(b[mask,0]-a[mask,0],weights=w),median_delta_resid=quantile(b[mask,1]-a[mask,1],w,[.5])[0]))
    if stage=='factor':
        v=np.stack([metrics[k]['score']['chosen'][:,0] for k in OPT])
        delta=(v[3]-v[2])-(v[1]-v[0])
        cellspec=np.c_[p['chosen'],p['north'],phase_group(p),np.digitize(p['common_observed_r'],[18,20])]
        mask=common&np.isfinite(delta);est=[];boot=[]
        for cell in np.unique(cellspec[mask],axis=0):
            use=mask&(cellspec==cell).all(1)
            if use.sum()<32:continue
            a=np.zeros((use.sum(),1));r,bt,_=paired_delta(a,delta[use,None],weights[use],block[use],draws,full_metrics=False);est.append(r['gain']);boot.append(bt)
        result=dict(common_ref=mask.sum(),ess=ess(weights[mask]),cells=len(est))
        if est:result.update(equal_cell_gain=np.mean(est),lower95=interval(np.mean(boot,axis=0))[0],upper95=interval(np.mean(boot,axis=0))[1],object_gain=np.average(delta[mask],weights=weights[mask]))
        write(role,stage,'interaction',[result])
    for d in dec:
        focus=[x for x in rows if x['selection']==d['selection'] and x['reference']=='chosen' and x['domain'] in ('ordinary_dwarf','faint_20_21')]
        good=[x for x in cells if x['selection']==d['selection'] and x['global_cell']]
        adequate=all(x['common_n']>=32 and x['blocks']>=2 for x in focus) and any(x['population']=='dwarf' for x in good) and any(x['magnitude']=='20–21' for x in good)
        d['gate']='unresolved' if not (adequate and good) else 'pass' if d['passed'] else 'fail'
    write(role,stage,'statistics',rows);write(role,stage,'cells',cells);write(role,stage,'domains',dist)
    if bs:write(role,stage,'sky_blocks',bs)
    save_json(TAB/f'{stage}_{role}_decision.json',dec)
    atomic_npz(ROOT/f'{stage}_{role}_pairs.npz',ls_id=p['ls_id'],weight=weights,sky_block=p['sky_block'],**ids)

def systems(role,p,z,stage,pairs):
    w=p['weight'];mag=p['common_observed_r'];v={};rows=[]
    stream=role=='GD-1'
    if stream:
        train_blocks=np.unique(read(ROOT/'rosters/training.npz',['sky_block'])['sky_block'])
        held_block=~np.isin(p['sky_block'],train_blocks)
    for name,a in z.items():
        i=a['row'];mass=a['mass'];e=a['mu_edges'];ref=p['mu'][i]
        score=np.full((len(w),8),np.nan)
        if len(i):
            dm=a['mu'][:,2]-ref
            window=histogram_cdf(e,mass,ref+.5)-histogram_cdf(e,mass,ref-.5)
            log=np.full(len(i),np.nan) if stream else normal_log_score(e,mass,ref,p['scale_common_sigma'][i])
            score[i]=np.c_[dm,np.expm1(np.log(10)*dm/5),window,log,histogram_cdf(e,mass,10.),abs(dm)<=.5,(a['mu'][:,1]<=ref)&(a['mu'][:,3]>=ref),a['mu'][:,3]-a['mu'][:,1]]
        v[name]=score
    for cand,base in pairs:
        for label in np.unique(p['group'] if stream else p['system']):
            sysmask=(p['group'] if stream else p['system'])==label
            ranges=[('all',np.ones(len(w),bool))]
            if stream:ranges += [('whole_block_held',held_block),('member_held_training_block',~held_block)]+[(f'phi1_{x}_{x+5}',(p['phi1']>=x)&(p['phi1']<x+5)) for x in np.arange(-50,5,5)]
            else:ranges += [(str(lo)+'-'+str(hi),(mag>=lo)&(mag<hi)) for lo,hi in [(0,16),(16,18),(18,20),(20,21)]]
            for domain,mask in ranges:
                par=sysmask&mask;ix=np.flatnonzero(par&z[cand]['supported']&z[base]['supported']);ww=w[ix]
                r=dict(candidate=cand,base=base,system=label,domain=domain,parent=par.sum(),common=len(ix),base_supported=(par&z[base]['supported']).sum(),candidate_supported=(par&z[cand]['supported']).sum(),ess=ess(ww),identity=digest(p['ls_id'][ix]))
                if len(ix):
                    for key,name in [('base',base),('candidate',cand)]:
                        x=v[name][ix];med=lambda col:quantile(col,ww,[.5])[0]
                        r.update({key+'_'+k:y for k,y in dict(bias=med(x[:,0]),sigma_rel=1.4826*med(abs(x[:,1]-med(x[:,1]))),tail=np.average(abs(x[:,0])>1,weights=ww),window=np.average(x[:,2],weights=ww),logscore=np.average(x[:,3],weights=ww),p_lt1kpc=np.average(x[:,4],weights=ww),recovered=np.average(x[:,5],weights=ww),coverage68=np.average(x[:,6],weights=ww),width68=med(x[:,7])).items()})
                    if not stream:
                        rng=np.random.default_rng(20261203); shifts=rng.normal(0,p['scale_common_sigma'][ix[0]],384);rep=[]
                        strata=np.digitize(mag[ix],[16,18,20,20.5]);parts=[np.flatnonzero(strata==k) for k in np.unique(strata)]
                        for shift in shifts:
                            j=np.concatenate([rng.choice(k,len(k)) for k in parts]);q=ix[j];wt=w[q]
                            rep.append(abs(quantile(v[base][q,0],wt,[.5])[0]-shift)-abs(quantile(v[cand][q,0],wt,[.5])[0]-shift))
                        r['bias_gain_lo95'],r['bias_gain_hi95']=np.quantile(rep,[.025,.975])
                rows.append(r)
    write(role,stage,'systems',rows)

def run(stage,role):
    require_compute();TAB.mkdir(exist_ok=True,parents=True);p=roster(role);pairs=SCOPES[stage].copy()
    if stage=='cache' and role.endswith('clusters'):pairs=[(k,'production_C') for k in OLD[1:]]
    if role=='GD-1':pairs=[(a,b) for a,b in pairs if a in BASES+SKY+['Gaia-CM10'] and b in OPT+['production_C']]
    if role in ('faint','E-COSMOS','ELAIS-N1'):pairs=[(a,b) for a,b in pairs if b not in ('CM','production_C')]
    if role in ('faint','E-COSMOS','ELAIS-N1') and stage=='factor':pairs.append(('H','G'))
    marker=ROOT/'score_receipts'/f'{stage}_{role}.json'
    if marker.exists():
        r=json.loads(marker.read_text())
        assert r['protocol']==sha(PROTOCOL) and r['source_ids']==digest(p['ls_id'])
        assert all(sha(TAB/name)==value for name,value in r['outputs'].items())
        return
    names=set(x for pair in pairs for x in pair)
    if role.endswith('fields') and stage=='cache':names.update(OLD)
    z=arms(role,p,sorted(names));supports(role,p,z,stage)
    if role.endswith('fields'):field(role,p,z,stage,pairs)
    elif role.endswith('clusters') or role=='GD-1':systems(role,p,z,stage,pairs)
    else:
        out=[]
        for cand,base in pairs:
            for lo,hi in [(0,23),(20,21),(21,22),(22,23),(21,23)]:
                domain=(p['common_observed_r']>=lo)&(p['common_observed_r']<hi)
                i=np.flatnonzero(domain&z[cand]['supported']&z[base]['supported']);w=p['weight'][i]
                line=dict(candidate=cand,base=base,r_low=lo,r_high=hi,n=len(i),parent=domain.sum(),ess=ess(w))
                if len(i):
                    d=[];far=[]
                    for key in (cand,base):
                        a=z[key];j=np.searchsorted(a['row'],i);d.append(a['mu'][j,2])
                        far.append(1-histogram_cdf(a['mu_edges'][j],a['mass'][j],10+5*np.log10(5.)))
                    dm=d[0]-d[1];dp=far[0]-far[1]
                    line.update(median_dmu=quantile(dm,w,[.5])[0],large_dmu=np.average(abs(dm)>=.5,weights=w),median_change_far=quantile(dp,w,[.5])[0],sensitive_fraction=np.average((abs(dm)>=.5)|(abs(dp)>=.2),weights=w))
                out.append(line)
        write(role,stage,'depth',out)
    marker.parent.mkdir(exist_ok=True)
    save_json(marker,dict(stage=stage,role=role,protocol=sha(PROTOCOL),source_ids=digest(p['ls_id']),
              code=sha(Path(__file__)),outputs={f.name:sha(f) for f in TAB.glob(f'{stage}_{role}_*')}))
if __name__=='__main__':
    for role in sys.argv[2:]:
        if sys.argv[1]=='cache_absolute':
            require_compute();p=roster(role);z=arms(role,p,[*OLD,'W1_route'])
            field(role,p,z,'cache',SCOPES['cache'],absolute_only=True)
        else:run(sys.argv[1],role)
