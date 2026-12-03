"""Count marginal CMD coverage and luminosity distributions conditional on two colours."""
import json
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from project_tiles import OUT,S,PHY,sha,require_compute,save_json,atomic_npz
from photdis_closeout_common import read
from sweeps import GR,RED
from common import GR as GR_BOX,RZ as RZ_BOX,MG
from unified_sample_training_pool import index

TAB=OUT/'tables'


def save_geometric_columns(frozen):
    """Keep directly usable selection flags and sigma_eff in source order beside the frozen rosters."""
    dest=OUT/'gaia_labels'
    dest.mkdir(exist_ok=True)
    receipts={}
    for name in ['training',*frozen['roles']]:
        path=OUT/'rosters'/f'{name}.npz'
        with np.load(path) as src:
            prefix='' if name=='training' else 'gaia_'
            snr=src['snr_parallax' if name=='training' else 'gaia_snr_new']
            error_key=prefix+'parallax_error'
            if error_key in src:
                error=np.asarray(src[error_key],float)
                effective=np.where(np.isfinite(error)&(error>0),np.hypot(error,.015),np.nan)
            else:
                # Faint/deep rosters without general astrometry contain only qualified geometric errors.
                mu=src['gaia_mu_new']
                effective=np.divide(10**((10-mu)/5),snr,out=np.full_like(snr,np.nan),where=np.isfinite(mu)&(snr>0))
            file=dest/path.name
            atomic_npz(file,ls_id=src['ls_id'],source_id=src['source_id'],TYPE=src['TYPE'],
                       sigma_eff_mas=effective,gaia10_qualified=snr>=10,gaia20_qualified=snr>=20)
        receipts[name]=dict(n=len(snr),n10=int((snr>=10).sum()),n20=int((snr>=20).sum()),
                            roster=sha(path),sha256=sha(file))
    save_json(TAB/'gaia_label_columns.json',receipts)


def run():
    require_compute();TAB.mkdir(exist_ok=True)
    frozen=json.loads((OUT/'freeze.json').read_text())
    save_geometric_columns(frozen)
    source=read(OUT/'rosters/training.npz',('ls_id','snr_parallax','common_mag0','label_Mg','label_sigma_Mg','label_sigma_mu','parallax_error','north','common_observed_r','w1'))
    hess={}; medges=np.arange(-10.,21.001,.2)
    noise=[]
    sn=source['snr_parallax']
    for group,keep in [('all10',sn>=10),('extra10_20',(sn>=10)&(sn<20)),('ge20',sn>=20),('w1',source['w1'])]:
        for quantity in ('common_observed_r','label_Mg','parallax_error','label_sigma_mu','label_sigma_Mg'):
            v=source[quantity][keep]
            if len(v):
                q=np.quantile(v,[.025,.16,.5,.84,.975])
                noise.append(dict(pool=group,variable=quantity,n=len(v),p025=q[0],p16=q[1],median=q[2],p84=q[3],p975=q[4]))
    pd.DataFrame(noise).to_csv(TAB/'training_label_precision.csv',index=False)
    layers={}; counts=Counter(); failed=Counter()
    qual=[];lfs=[]; distributions={}; sky=Counter(); spectral=Counter()
    for stamp in (S/'native').glob('*/complete.json'):
        orig=json.loads(stamp.read_text()); side=stamp.parent.name.split('_')[0]
        for key,value in orig['counts'].items():counts[(side,'original_native_'+key)]+=value
    sample={Path(x['path']).parent.name:Path(x['path']) for x in json.loads((S/'sample/partitions.json').read_text())}
    registry={Path(x['path']).stem:Path(x['path']) for x in json.loads((S/'training/registry.json').read_text())}
    pos=read(OUT/'positions.npz')
    motion=np.hypot(pos['pmra'],pos['pmdec'])
    colours=-np.diff(pos['common_mag0'],axis=1)
    ast=[]
    for label,include in [('all',np.ones(len(motion),bool)),('pm_above_100_mas_yr',motion>100),('recovered',pos['position_ok'])]:
        row=dict(group=label,n=int(include.sum()))
        for key,x in [('pm_mas_yr',motion),('original_arcsec',pos['original_arcsec']),('propagated_arcsec',pos['propagated_arcsec']),
                      ('ls_epoch',pos['ls_epoch']),('gaia_epoch',pos['gaia_epoch']),('gr',colours[:,0]),('rz',colours[:,1])]:
            v=x[include&np.isfinite(x)];row[key+'_n']=len(v)
            if len(v):
                for k,val in zip(('p16','p50','p84'),np.quantile(v,[.16,.5,.84])):row[key+'_'+k]=val
        ast.append(row)
    pd.DataFrame(ast).to_csv(TAB/'position_recheck.csv',index=False)
    recovered=pos['ls_id'][pos['position_ok']&pos['other_quality']]
    for path in sorted((OUT/'sweeps').glob('*.npz')):
        side=path.stem.split('_')[0]
        receipt=json.loads(path.with_suffix('.json').read_text())
        for k in ('parent','id','exact_gaia','fail_g','fail_r','fail_z','after_g','after_r','after_z'):
            counts[(side,k)]+=receipt[k]
        with np.load(sample[path.stem]) as parent:
            ids,n=np.unique(parent['sky_block'],return_counts=True)
            for b,cnt in zip(ids,n):sky[(side,'parent',int(b))]+=int(cnt)
        if path.stem in registry:
            with np.load(registry[path.stem]) as ref:
                ids,n=np.unique(ref['sky_block'][ref['candidate_gaia']],return_counts=True)
                ix=index(source['ls_id'],ref['ls_id']);found=ix>=0
                si,pi=ref['specdis_qualified'][found],ref['spdist_qualified'][found]
                for arm,sel in [('fit10',np.ones(len(si),bool)),('fit20',source['snr_parallax'][ix[found]]>=20),('w1fit',source['w1'][ix[found]])]:
                    for label,valid in [('SpecDis',si),('SPDist',pi),('both',si&pi),('neither',~(si|pi))]:
                        spectral[(arm,label)]+=int((sel&valid).sum())
                for b,cnt in zip(ids,n):sky[(side,'exact_gaia',int(b))]+=int(cnt)
        with np.load(path) as a:
            for k in ('cmd_parent','cmd_id','cmd_opt','cmd_exact'):
                layers.setdefault((side,k),np.zeros((len(GR)-1,len(RED)-1),dtype='i8'))[:]+=a[k]
            if not len(a['ls_id']):continue
            c=a['parallax_corrected'].astype(float)
            snr=c/np.hypot(a['parallax_error'].astype(float),.015)
            ok=a['candidate'] & (a['signed_quality']|np.isin(a['ls_id'],recovered)) & (a['non_single_star']==0)
            r=a['common_observed_r'];blocks=a['sky_block'];m=a['common_mag0']; gr=m[:,0]-m[:,1];rz=m[:,1]-m[:,2]
            base=ok&(snr>=10)&a['optical20']
            w1=np.ones(len(r),bool)
            for gate,good in [('finite_flux_ivar',np.isfinite(a['wise_flux'][:,0])&np.isfinite(a['wise_flux_ivar'][:,0])&(a['wise_flux_ivar'][:,0]>0)),
                       ('transmission',(a['wise_mw_transmission'][:,0]>0)&(a['wise_mw_transmission'][:,0]<=1)),
                       ('nobs',a['wise_nobs'][:,0]>=1),('wisemask',a['wise_wisemask'][:,0]==0),
                       ('fracflux',np.isfinite(a['wise_fracflux'][:,0])&(a['wise_fracflux'][:,0]<1)),('snr20',a['wise_snr'][:,0]>20)]:
                failed[(side,gate,'single_fail')]+=int((base&~good).sum())
                failed[(side,gate,'sequential_fail')]+=int((base&w1&~good).sum());w1&=good
            np.testing.assert_array_equal(w1,a['w1'])
            for name,mask in [('geometry10',ok&(snr>=10)),('gaia10',base),('gaia15',base&(snr>=15)),('gaia20',base&(snr>=20)),
                        ('extra10_20',base&(snr<20)),('w1',base&w1),('w1_with_w2_quality',base&w1&a['q12']),
                        ('fit10',base&(a['role']==1)&~a['reserved']),('fit20',base&(snr>=20)&(a['role']==1)&~a['reserved'])]:
                count=int(mask.sum())
                counts[(side,name)]+=count
                hist=np.histogram2d(gr[mask],r[mask],bins=(GR,RED))[0]
                layers.setdefault((side,name),np.zeros_like(hist,dtype='i8'))[:]+=hist.astype('i8')
                if count:
                    bb,nn=np.unique(blocks[mask],return_counts=True)
                    for b,cnt in zip(bb,nn):sky[(side,name,int(b))]+=int(cnt)
                    modulus=10-5*np.log10(c[mask])
                    variables=[('mu',modulus,np.r_[-np.inf,np.arange(-2.,23.,.25),np.inf]),
                               ('Mg',m[mask,0]-modulus,MG),('gr',gr[mask],GR),('rz',rz[mask],RZ_BOX),
                               ('r',r[mask],RED),('sigma_mu',(5/np.log(10))/snr[mask],np.r_[0,np.arange(.005,.226,.005),np.inf])]
                    for var,vals,edges in variables:
                        hist,_=np.histogram(vals,bins=edges)
                        key=(side,name,var)
                        if key not in distributions:distributions[key]=(edges,hist)
                        else:distributions[key][1][:]+=hist
                if count and name in ('gaia10','gaia15','gaia20','extra10_20','w1','fit10','fit20'):
                    absolute=m[mask,0]+5*np.log10(c[mask])-10
                    hess.setdefault(name,np.zeros((len(GR)-1,len(medges)-1),'i8'))[:]+=np.histogram2d(gr[mask],absolute,bins=(GR,medges))[0].astype('i8')
                    h=np.histogramdd((gr[mask],rz[mask],absolute),bins=(GR_BOX,RZ_BOX,MG))[0]
                    j,k,l=np.where(h)
                    lfs.append(pd.DataFrame(dict(side=side,pool=name,gr=j,rz=k,mg=l,n=h[j,k,l].astype(int))))
    hist_rows=[]
    for (side,name,var),(edges,h) in distributions.items():
        use=np.flatnonzero(h)
        hist_rows.append(pd.DataFrame(dict(side=side,pool=name,variable=var,low=edges[use],high=edges[use+1],n=h[use])))
    pd.concat(hist_rows).to_csv(TAB/'geometry_distributions.csv.gz',index=False)
    pd.DataFrame([dict(side=side,pool=name,sky_block=b,n=n) for (side,name,b),n in sky.items()]).to_csv(TAB/'sky_coverage.csv.gz',index=False)
    pixels=[]
    for name,h in hess.items():
        i,j=np.where(h)
        pixels.append(pd.DataFrame(dict(pool=name,gr_low=GR[i],gr_high=GR[i+1],Mg_low=medges[j],Mg_high=medges[j+1],n=h[i,j])))
    pd.concat(pixels).to_csv(TAB/'absolute_cmd.csv.gz',index=False)
    lf=pd.concat(lfs).groupby(['side','pool','gr','rz','mg']).n.sum().reset_index()
    lf['conditional_fraction']=lf.n/lf.groupby(['side','pool','gr','rz']).n.transform('sum')
    lf.to_csv(TAB/'conditional_luminosity.csv.gz',index=False)
    # Compare within fixed colour cells, giving each historical population its explicit estimand.
    old=pd.read_csv(PHY/'tables/reference_lf.csv.gz')
    new=lf.groupby(['pool','gr','rz','mg'],as_index=False).n.sum()
    hist=[]
    for label,key,frame in [('mixed_eligible','eligible',old),('mixed_fit','fit',old),
                             ('old_Gaia_chosen','eligible',old[old.source==0]),('mixed_fit_ipw','ipw',old)]:
        o=frame.groupby(['gr','rz','Mg'])[key].sum().rename('n').reset_index().rename(columns={'Mg':'mg'})
        o['pool']=label;hist.append(o)
    long=pd.concat([new,*hist],ignore_index=True)
    wide=long.pivot_table(index=['gr','rz','mg'],columns='pool',values='n',fill_value=0)
    shifts=[]
    for (gr,rz),cell in wide.groupby(level=['gr','rz']):
        for a,b in [('fit10','fit20'),('extra10_20','gaia20'),('w1','gaia10'),('fit10','mixed_eligible'),
                    ('fit10','old_Gaia_chosen'),('mixed_fit','mixed_eligible'),('mixed_fit_ipw','mixed_eligible')]:
            x,y=cell[a].to_numpy(),cell[b].to_numpy()
            if x.sum() and y.sum():
                shifts.append(dict(pool=a,comparison=b,gr=gr,rz=rz,n_a=x.sum(),n_b=y.sum(),
                   total_variation=.5*np.abs(x/x.sum()-y/y.sum()).sum(),
                   relative_colour_frequency=(x.sum()/wide[a].sum())/(y.sum()/wide[b].sum())))
    pd.DataFrame(shifts).to_csv(TAB/'conditional_lf_shifts.csv',index=False)
    for (side,name),h in layers.items():
        i,j=np.where(h>0)
        qual.append(pd.DataFrame(dict(side=side,layer=name,gr_bin=i,r_bin=j,g_r_low=GR[i],g_r_high=GR[i+1],r_low=RED[j],r_high=RED[j+1],n=h[i,j])))
    pd.concat(qual).to_csv(TAB/'cmd_coverage.csv.gz',index=False)
    rows=[dict(side=side,quantity=k,n=v) for (side,k),v in counts.items()]
    rows.extend(dict(side=side,quantity='W1_'+gate+'_'+kind,n=v) for (side,gate,kind),v in failed.items())
    rows.extend(dict(side='combined',quantity=k,n=v) for k,v in frozen['counts'].items())
    pd.DataFrame([dict(pool=pool,channel=channel,n=n) for (pool,channel),n in spectral.items()]).to_csv(
        TAB/'spectroscopic_counterparts_in_training.csv',index=False)
    pd.DataFrame(rows).to_csv(TAB/'census.csv',index=False)
    assert sum(v for (s,k),v in counts.items() if k=='parent')==293399980
    assert sum(v for (s,k),v in counts.items() if k=='exact_gaia')==147679603
    assert sum(v for (s,k),v in counts.items() if k=='fit10')==len(source['ls_id'])
    assert sum(v for (s,k),v in counts.items() if k=='fit20')==frozen['training']['g20']
    save_json(TAB/'census_check.json',dict(parent=293399980,source=sha(OUT/'freeze.json'),colour_edges=GR_BOX,
             rz_edges=RZ_BOX,Mg_edges=MG,archive_note='LF bins in the original physical comparison use the same edges.'))


if __name__=='__main__':run()
