"""Keep the exact Gaia roster, append eligible spectroscopy once per native identity."""
import json
from collections import Counter
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from common import *
from unified_sample_training_pool import index
from unified_sample_model import model_inputs
from photdis.unified_photometry import magnitudes,to_common
from photdis_advisor_statistics import chosen_refs
from paired_evaluation import AD,load

KEYS=['ls_id','identity','TYPE','source_id','common_mag0','common_observed_r','l','b','north','sky_block','label_mu','label_Mg','label_sigma_mu']
def run():
    require_compute()
    TAB.mkdir(parents=True,exist_ok=True);(ROOT/'rosters').mkdir(exist_ok=True)
    if (ROOT/'freeze.json').exists():
        assert json.loads((ROOT/'freeze.json').read_text())['protocol']==sha(PROTOCOL)
        return
    previous=json.loads((GAIA/'freeze.json').read_text())
    gp=GAIA/'rosters/training.npz';assert sha(gp)==previous['training']['sha256']
    g=read(gp,KEYS+['snr_parallax']);assert len(g['identity'])==6493337
    g['label_source']=np.zeros(len(g['ls_id']),'i1');g['stratum']=np.where(g.pop('snr_parallax')>=20,1,0).astype('i1')
    mem=read(S/'systems/members.npz');assert (mem['TYPE']==b'PSF').all()
    roles=[roster(r) for r in previous['roles']]
    heldls=np.unique(np.concatenate([mem['ls_id']]+[v['ls_id'] for v in roles]))
    heldid=np.unique(np.concatenate([mem['source_id']]+[v['source_id'] for v in roles]));heldid=heldid[heldid>0]
    assert not np.intersect1d(heldls,g['ls_id']).size and not np.intersect1d(heldid,g['source_id']).size
    stream=take(mem,mem['system']=='GD-1');coord=SkyCoord(stream['RA']*u.deg,stream['DEC']*u.deg).galactic
    stream.update(l=coord.l.deg,b=coord.b.deg,weight=np.ones(len(coord)));atomic_npz(ROOT/'rosters/GD-1.npz',**stream)
    counts=Counter();flow=Counter();extra=[];resids=[]; audit=[]
    scales=json.loads((S/'training/scales.json').read_text())['offset_mu']
    reg=json.loads((S/'training/registry.json').read_text())
    heldblocks=np.unique(np.concatenate([roster(r)['sky_block'] for r in ('development_fields','fixed_review_fields')]))
    for record in reg:
        path=Path(record['path'])
        with np.load(path) as v:
            ids=v['ls_id'];ga=index(g['ls_id'],ids)
            sd=v['specdis_qualified'];sp=v['spdist_qualified']; eligible=sd|sp
            if not eligible.any(): continue
            ix=np.flatnonzero(eligible);ga=ga[ix];sd=sd[ix];sp=sp[ix]
            q={k:v[k][ix] for k in ('ls_id','source_id','identity','TYPE','l','b','north','sky_block','common_mag0','common_observed_r','flux','flux_ivar','reference_role','class_label','feh','specdis_mu','spdist_mu','specdis_sigma_mu','spdist_sigma_mu','gaia_geometry_quality')}
        assert (q['TYPE']==b'PSF').all()
        opt=(q.pop('flux')*np.sqrt(q.pop('flux_ivar'))>20).all(1);train=q.pop('reference_role')==1
        excluded=np.isin(q['ls_id'],heldls)|np.isin(q['source_id'],heldid)
        use=opt&train&~excluded
        for label,sel in [('SpecDis',sd),('SPDist',sp),('both',sd&sp)]:
            for stage,mask in [('qualified_matched',True),('optical20',opt),('spatial_train',opt&train),('identity_clean',use),('already_Gaia10',use&(ga>=0)),('spectral_only',use&(ga<0))]:
                counts[(label,stage)]+=int(np.sum(sel&mask))
        src=np.where(sd,1,2).astype('i1')
        old=np.where(q['gaia_geometry_quality'],0,src)
        channel=np.where(ga>=0,0,src)
        for i in range(3):
            for j in range(3):flow[(i,j)]+=int((use&(old==i)&(channel==j)).sum())
        for j,(key,qual) in enumerate([('specdis',sd),('spdist',sp)]):
            overlap=use&(ga>=0)&qual
            if overlap.any():resids.append((key,q[key+'_mu'][overlap]+scales[key]-g['label_mu'][ga[overlap]]))
        q['label_mu']=np.where(sd,q['specdis_mu']+scales['specdis'],q['spdist_mu']+scales['spdist']).astype('f8')
        q['label_sigma_mu']=np.where(sd,q['specdis_sigma_mu'],q['spdist_sigma_mu'])
        q['label_Mg']=q['common_mag0'][:,0]-q['label_mu'];q['label_source']=src;q['stratum']=src+1
        add=use&(ga<0)
        if add.any():extra.append({k:q[k][add] for k in g})
        for j in range(4):
            sel=use & (np.where(ga>=0,g['stratum'][np.maximum(0,ga)],src+1)==j)
            if sel.any():audit.append((j,q['feh'][sel],q['class_label'][sel]))
    out={k:np.concatenate([g[k]]+[x[k] for x in extra]) for k in g}
    assert len(np.unique(out['ls_id']))==len(np.unique(out['identity']))==len(out['ls_id'])
    assert not np.intersect1d(heldblocks,out['sky_block']).size
    assert np.all(np.isfinite(out['label_mu']+out['label_sigma_mu']+out['label_Mg'])) and np.all(out['label_sigma_mu']>0)
    target=ROOT/'rosters/training.npz';atomic_npz(target,**out)
    pd.DataFrame([dict(channel=k,stage=s,n=n) for (k,s),n in counts.items()]).to_csv(TAB/'spectral_flow.csv',index=False)
    pd.DataFrame([dict(old=i,new=j,n=n) for (i,j),n in flow.items()]).to_csv(TAB/'label_transitions.csv',index=False)
    pp=[]
    for j in range(4):
        mask=out['stratum']==j;m=out['common_mag0'][mask]; yy=[x for x in audit if x[0]==j]
        samples={'gr':m[:,0]-m[:,1],'rz':m[:,1]-m[:,2],'g0':m[:,0],'Mg':out['label_Mg'][mask],'kpc':10**((out['label_mu'][mask]-10)/5),'l':out['l'][mask],'b':out['b'][mask],'sigma_mu':out['label_sigma_mu'][mask]}
        if yy:samples.update(spectral_overlap_feh=np.concatenate([x[1] for x in yy]),spectral_overlap_class=np.concatenate([x[2] for x in yy]))
        for k,x in samples.items():
            x=x[np.isfinite(x)]
            if len(x):pp.append(dict(stratum=j,quantity=k,n=len(x),**dict(zip(['p05','p50','p95'],np.quantile(x,[.05,.5,.95])))))
    for k in scales:
        v=[x for name,x in resids if name==k]
        if v:
            x=np.concatenate(v);pp.append(dict(stratum=k,quantity='spectral_minus_Gaia_mu',n=len(x),**dict(zip(['p05','p50','p95'],np.quantile(x,[.05,.5,.95])))))
    pd.DataFrame(pp).to_csv(TAB/'training_distributions.csv',index=False)
    save_json(ROOT/'freeze.json',dict(protocol=sha(PROTOCOL),gaia_freeze=sha(GAIA/'freeze.json'),registry=sha(S/'training/registry.json'),registry_partitions=len(reg),training_sha=sha(target),n=len(out['ls_id']),gaia_n=len(g['ls_id']),source_counts=np.bincount(out['label_source']),identity=digest(out['identity']),target=digest(out['label_Mg']),scales=scales,spatial_overlap=0,gd1=len(stream['ls_id']),gd1_sha=sha(ROOT/'rosters/GD-1.npz'),excluded_dual_ids=True))
if __name__=='__main__':run()
