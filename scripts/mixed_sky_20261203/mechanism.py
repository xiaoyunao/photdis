"""Reconstruct each selected QRF leaf directly from its unit-weight training labels."""
import joblib
import numpy as np
import pandas as pd
from mixed_common import *
from paired_evaluation import load
from photdis.unified_photometry import magnitudes,to_common
from unified_sample_model import model_inputs

def select():
    targets=[]
    for role in ['fixed_review_clusters','fixed_review_fields']:
        p=roster(role);ref=p['mu'] if 'system' in p else p['label_mu']
        z=load(role,p,'Gaia-CM10');c=load(role,p,'Gaia-C10')
        pred=np.full(len(ref),np.nan);pred[z['row']]=z['mu'][:,2];resid=pred-ref
        faint=(p['common_observed_r']>=20)&(p['common_observed_r']<21)&c['supported']
        if 'system' in p:
            groups=[(s,faint&(p['system']==s)&(resid < -5)) for s in np.unique(p['system'])]
        else:
            groups=[('faint_field_failure',faint&(resid < -5)),
                    ('faint_field_control',faint&(abs(resid)<.5)),
                    ('near_Gaia',c['supported']&(p['gaia_snr_new']>=20)&(p['gaia_mu_new']<11.50515)&(abs(pred-p['gaia_mu_new'])<.5))]
        for category,mask in groups:
            ix=np.flatnonzero(mask);g=p['common_mag0']
            if category=='faint_field_control' and len(ix):
                orig=[t for t in targets if t['category']=='faint_field_failure'];sel=[]
                for t in orig:
                    if not len(ix):break
                    dif=g[ix]-np.array([t[k] for k in ('g0','r0','z0')])
                    j=np.argmin(((-np.diff(dif,axis=1)/.1)**2).sum(1)+(dif[:,0]/.25)**2)
                    sel.append(ix[j]);ix=np.delete(ix,j)
                ix=np.array(sel,int)
            elif len(ix):
                ix=ix[np.argsort(g[ix,0]-g[ix,1],kind='stable')];ix=ix[np.linspace(0,len(ix)-1,min(4,len(ix))).astype(int)]
            for i in ix:
                t=dict(category=category,role=role,ls_id=p['ls_id'][i],row=i,g0=g[i,0],r0=g[i,1],z0=g[i,2],
                       mu_ref=p['gaia_mu_new'][i] if category=='near_Gaia' else ref[i],observed_r=p['common_observed_r'][i])
                for name,m in [('C10',c),('CM10',z)]:
                    k=np.flatnonzero(m['row']==i).item();t[name+'_mu']=m['mu'][k,2]
                targets.append(t)
    assert 20<=len(targets)<=50
    return pd.DataFrame(targets)

def run():
    require_compute();directory=ROOT/'leaf_members';directory.mkdir(exist_ok=True,parents=True);TAB.mkdir(exist_ok=True)
    target=select();target.to_csv(TAB/'mechanism_targets.csv',index=False)
    p=read(GAIA/'rosters/training.npz',['TYPE','source_id','ls_id','label_Mg','label_mu','common_mag0','parallax','zpt','parallax_corrected','parallax_error','snr_parallax','flux','flux_ivar','mw_transmission','north'])
    assert np.all(p['TYPE']==b'PSF') and ((p['flux']*np.sqrt(p['flux_ivar']))>20).all()
    np.testing.assert_allclose(p['parallax']-p['zpt'],p['parallax_corrected'],rtol=2e-6,atol=2e-5)
    np.testing.assert_allclose(10-5*np.log10(p['parallax_corrected'].astype(float)),p['label_mu'])
    np.testing.assert_allclose(p['snr_parallax'],p['parallax_corrected']/np.hypot(p['parallax_error'].astype(float),.015))
    mag=magnitudes(p['flux'].astype(float),p['mw_transmission'].astype(float))
    north=p['north'];mag[north]=to_common(mag[north],model_inputs()[0][0]);np.testing.assert_allclose(mag,p['common_mag0'],atol=1e-5)
    y=p['label_Mg'];np.testing.assert_allclose(y,p['common_mag0'][:,0]-p['label_mu'])
    data=target[['g0','r0','z0']].to_numpy(dtype=p['common_mag0'].dtype);heads=[];neighbors=[];dense=[];size=len(target)
    for name in ['Gaia-C10','Gaia-CM10']:
        model=joblib.load(GAIA/'models'/f'{name}.joblib',mmap_mode='r')
        np.testing.assert_array_equal(model.training_LSID,p['ls_id']);np.testing.assert_array_equal(model.training_identity,p['source_id'])
        x=model.feature_matrix(p['common_mag0']).astype('f4');query=model.feature_matrix(data)
        np.testing.assert_allclose(query[:,:2],-np.diff(data,axis=1))
        if name=='Gaia-CM10':np.testing.assert_array_equal(query[:,2],data[:,0])
        dist,near=model.nn.kneighbors((query-model.mean)/model.scale,n_neighbors=64)
        for i,rows in enumerate(near):
            for k,r in enumerate(rows):
                neighbors.append(dict(target=target.ls_id[i],model=name,rank=k+1,distance=dist[i,k],ls_id=p['ls_id'][r],source_id=p['source_id'][r],Mg=y[r],g0=p['common_mag0'][r,0],parallax_mas=p['parallax'][r],zero_point_mas=p['zpt'][r],corrected_mas=p['parallax_corrected'][r],effective_snr=p['snr_parallax'][r],label_source='Gaia10'))
        hist=np.zeros((size,len(model.centers)));mean=np.zeros(size);trees=len(model.tables)
        for j,tree in enumerate(model.forest.estimators_):
            leaves=tree.apply(query);codes=tree.apply(x);unique=np.unique(leaves)
            lookup=np.zeros(tree.tree_.node_count,bool);lookup[unique]=True
            rows=np.flatnonzero(lookup[codes]);nodes=codes[rows]
            order=np.argsort(nodes,kind='stable');rows=rows[order];nodes=nodes[order]
            boundaries=np.searchsorted(nodes,unique);counts=np.diff(np.r_[boundaries,len(rows)])
            atomic_npz(directory/f'{name}-tree{j:03}.npz',unique=unique,node_for_target=leaves,offset=boundaries,count=counts,training_row=rows.astype('i4'))
            for k,node in enumerate(unique):
                member=rows[boundaries[k]:boundaries[k]+counts[k]];v=y[member];h=np.histogram(v,bins=model.edges)[0]/len(v)
                np.testing.assert_allclose(h,model.tables[j][model.maps[j][node]],atol=2e-7)
                which=leaves==node;hist[which]+=h/trees;mean[which]+=v.mean()/trees
        q=model.distribution(query)[0]
        np.testing.assert_allclose(hist,q,atol=2e-6)
        raw=model.forest.predict(query);np.testing.assert_allclose(raw,mean,atol=2e-6)
        assert np.max(abs(mean-hist@model.centers))<=.050001
        for i,ls in enumerate(target.ls_id):
            nearhist=np.histogram(y[near[i]],bins=model.edges)[0]/near.shape[1]
            for t,hh in [('64 neighbours',nearhist),('128 tree leaves',hist[i])]:
                for b in np.flatnonzero(hh):dense.append(dict(target=ls,model=name,component=t,Mg=model.centers[b],probability=hh[b]))
            heads.append(dict(target=ls,model=name,forest_mean=raw[i],histogram_mean=hist[i]@model.centers,raw_mean=mean[i],P_Mg_ge10=hist[i,model.centers>=10].sum(),P_Mg_4_8=hist[i,(model.centers>=4)&(model.centers<8)].sum(),near_Mg_median=np.median(y[near[i]]),max_bin_error=np.max(abs(hist[i]-q[i]))))
    for name,v in [('mechanism_summary',heads),('mechanism_neighbours',neighbors),('mechanism_histograms',dense)]:
        pd.DataFrame(v).to_csv(TAB/(name+'.csv.gz'),index=False)
    save_json(ROOT/'mechanism.json',dict(targets=size,trees_per_model=trees,training=len(y),reconstruction_verified=True,leaf_weight='1 / (128 * members_in_leaf)',training_roster=sha(GAIA/'rosters/training.npz')))
if __name__=='__main__':run()
