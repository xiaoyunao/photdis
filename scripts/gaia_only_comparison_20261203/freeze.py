"""Freeze Gaia-only rosters and weights before accessing model performance."""
import json
import numpy as np
from pathlib import Path
from collections import Counter
from project_tiles import OUT, S, PHY, require_compute, atomic_npz, save_json, sha
from photdis_closeout_common import read
from unified_sample_training_pool import index
from photdis.stage1 import hash_ids
from photdis.gaia import join_gaia, derive_gaia_labels, SOURCE_ID_HEALPIX_FACTOR
from unified_sample_references import GAIA_ROOT
from unified_sample_calibration import unit
from photdis_advisor_roster import take

TRAIN=('TYPE','ls_id','source_id','common_mag0','common_observed_r','north','sky_block','flux','flux_ivar',
       'mw_transmission','RA','DEC','l','b','parallax','parallax_corrected','parallax_error','zpt',
       'snr_parallax','label_mu','label_sigma_mu','label_sigma_Mg','label_Mg','w1','wise_flux','wise_flux_ivar','wise_mw_transmission')
FLAGS=('optical20','signed_quality','non_single_star','position_ok','candidate','ls_epoch','role','historical_fit','reserved')
WISE=('w1','wise_flux','wise_flux_ivar','wise_mw_transmission')
ROLES=('development_fields','fixed_review_fields','development_clusters','fixed_review_clusters','faint','E-COSMOS','ELAIS-N1')


def geometry(p):
    c=p['parallax_corrected'].astype(float)
    e=np.hypot(p['parallax_error'].astype(float),.015)
    s=np.divide(c,e,out=np.full_like(c,np.nan),where=e>0)
    ok=p['candidate'] & p['signed_quality'] & p['position_ok'] & (p['non_single_star']==0)
    p['snr_parallax']=np.where(ok,s,np.nan)
    take=ok & (s>=10)
    mu=np.full_like(c,np.nan)
    mu[take]=10-5*np.log10(c[take])
    p.update(label_mu=mu,label_Mg=p['common_mag0'][:,0]-mu,
             label_sigma_mu=np.where(take,(5/np.log(10))/np.where(take,s,1),np.nan))
    # Random g and correlated northern transformation terms in the marginal Mg label.
    from physics import photometry,RATE
    f,cov=photometry(p,np.zeros(3))
    p['label_sigma_Mg']=np.hypot(p['label_sigma_mu'],np.sqrt(cov[:,0,0])/(RATE*f[:,0]))
    return take


def positions(p):
    g=join_gaia(p['source_id'],GAIA_ROOT)
    flags=derive_gaia_labels(g)
    epoch=p['ls_epoch']; dt=epoch-g['ref_epoch']
    ra=np.deg2rad(g['ra']); de=np.deg2rad(g['dec'])
    u=unit(g['ra'],g['dec'])
    east=np.c_[-np.sin(ra),np.cos(ra),np.zeros(len(ra))]
    north=np.c_[-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)]
    # Gaia pmra is mu_alpha*; at identical epochs no proper motion is required.
    pm=(g['pmra'][:,None]*east+g['pmdec'][:,None]*north)
    offset=np.where(dt[:,None]==0,0.,dt[:,None]*pm)*np.deg2rad(1/3600000)
    xyz=u+offset
    xyz/=np.linalg.norm(xyz,axis=1)[:,None]
    target=unit(p['RA'],p['DEC'])
    sep=lambda a: np.rad2deg(2*np.arcsin(np.clip(np.linalg.norm(a-target,axis=1)/2,0,1)))*3600
    d=sep(xyz)
    return dict(ls_id=p['ls_id'],source_id=p['source_id'],ls_epoch=epoch,gaia_epoch=g['ref_epoch'],pmra=g['pmra'],pmdec=g['pmdec'],
                original_arcsec=sep(u),propagated_arcsec=d,position_ok=np.isfinite(d)&(d<=1.5),
                other_quality=g['gaia_match']&flags['astro_quality']&flags['zpt_valid']&flags['finite_parallax']&~flags['contaminant_candidate'],
                non_single_star=g['non_single_star'],common_mag0=p['common_mag0'])


def concat(parts):
    return {k:np.concatenate([x[k] for x in parts]) for k in parts[0]}


def run():
    require_compute()
    cfg=json.loads(Path('gaia_only_comparison_20261203.json').read_text())
    assert (OUT/'sweeps.json').is_file()
    dest=OUT/'rosters'
    dest.mkdir(exist_ok=True)
    if (OUT/'freeze.json').exists():
        raise FileExistsError(OUT/'freeze.json')
    paths=sorted((OUT/'sweeps').glob('*.npz'))
    disputed=[]
    for path in paths:
        with np.load(path) as t:
            mask=t['candidate']&~t['position_ok']
            if mask.any():
                disputed.append({k:t[k][mask] for k in ('ls_id','source_id','RA','DEC','ls_epoch','common_mag0')})
    position=positions(concat(disputed))
    assert len(position['ls_id'])==1114
    atomic_npz(OUT/'positions.npz',**position)
    recovered=position['ls_id'][position['position_ok']]
    repaired=position['ls_id'][position['position_ok']&position['other_quality']]
    held={r:read(PHY/'rosters'/f'{r}.npz') for r in ROLES}
    reserved_ids=np.unique(np.concatenate([p['ls_id'] for p in held.values()]))
    gathered=[]; additional=[]; counts=Counter(); bindings={}; total=0
    # Sort all rosters identically for paired fits; keep only the fields used downstream.
    trains=[]
    for path in paths:
        with np.load(path) as t:
            keys=t.files
            if not len(t['ls_id']): continue
            p={k:t[k] for k in set((*FLAGS,*TRAIN))-{'snr_parallax','label_mu','label_Mg','label_sigma_mu','label_sigma_Mg'}}
        p['position_ok'] |= np.isin(p['ls_id'],recovered)
        p['signed_quality'] |= np.isin(p['ls_id'],repaired)
        eligible=geometry(p)
        eval_rows=np.isin(p['ls_id'],reserved_ids)
        if eval_rows.any():
            gathered.append({k:p[k][eval_rows] for k in ('ls_id','source_id','snr_parallax','label_mu','label_sigma_mu',*WISE)})
        keep=eligible&p['optical20']
        for thr in (10,15,20):
            g=eligible&(p['snr_parallax']>=thr)
            counts[f'geometry{thr}']+=int(g.sum())
            for role in range(5):
                m=g&p['optical20']&(p['role']==role)
                counts[f'g{thr}_role{role}']+=int(m.sum())
                counts[f'g{thr}_role{role}_w1']+=int((m&p['w1']).sum())
        use=keep&(p['role']==1)&~p['reserved']
        if use.any(): trains.append({k:p[k][use] for k in TRAIN})
        use=eligible&(p['snr_parallax']<20)&(p['role']==3)&~p['historical_fit']&~p['reserved']
        if use.any():
            # Bottom-k via a uniform identity hash; retain at most k provisional rows per partition.
            n=int(use.sum()); ii=np.flatnonzero(use)
            rank=hash_ids(p['source_id'][ii].astype('u8')+np.uint64(20261203))
            k=min(5000,n); ix=np.argsort(rank)[:k]
            additional.append(dict(**{key:p[key][ii[ix]] for key in TRAIN},rank=rank[ix]))
            total+=n
    q=concat(trains); del trains
    order=np.argsort(q['ls_id'])
    q=take(q,order)
    assert len(q['ls_id'])==len(np.unique(q['ls_id']))==len(np.unique(q['source_id']))
    q['identity']=q['source_id']
    atomic_npz(dest/'training.npz',**q)
    entry=dict(n=len(order),g20=int((q['snr_parallax']>=20).sum()),w10=int(q['w1'].sum()),sha256=sha(dest/'training.npz'))
    train_ls=q['ls_id'];train_gaia=q['source_id'];del q
    ev=concat(gathered);order=np.argsort(ev['ls_id'])
    ev=take(ev,order)
    for role,p in held.items():
        ix=index(ev['ls_id'],p['ls_id'])
        assert (ix>=0).all() and (p['TYPE']==b'PSF').all()
        np.testing.assert_array_equal(ev['source_id'][ix],p['source_id'])
        for key in WISE:p[key]=ev[key][ix]
        p.update(identity=np.where(p['source_id']>0,p['source_id'],-p['ls_id']),gaia_snr_new=ev['snr_parallax'][ix],
                 gaia_mu_new=ev['label_mu'][ix],gaia_sigma_new=ev['label_sigma_mu'][ix])
        assert not np.intersect1d(train_ls,p['ls_id']).size and not np.intersect1d(train_gaia,p['source_id']).size
        atomic_npz(dest/f'{role}.npz',**p)
        bindings[role]=dict(n=len(ix),sha256=sha(dest/f'{role}.npz'),w1=int(p['w1'].sum()),
            g10_20=int(((p['gaia_snr_new']>=10)&(p['gaia_snr_new']<20)).sum()),g20=int((p['gaia_snr_new']>=20).sum()))
    if bindings['fixed_review_fields']['g10_20']<cfg['additional_geometry']['minimum_for_no_topup'] and additional:
        p=concat(additional); idx=np.argsort(p['rank'])[:5000];p=take(p,idx)
        p.update(identity=p['source_id'],weight=np.full(len(idx),total/len(idx)),gaia_snr_new=p['snr_parallax'],
                 gaia_mu_new=p['label_mu'],gaia_sigma_new=p['label_sigma_mu'])
        atomic_npz(dest/'gaia_topup.npz',**p)
        bindings['gaia_topup']=dict(n=len(idx),parent=total,probability=len(idx)/total,sha256=sha(dest/'gaia_topup.npz'))
    save_json(OUT/'freeze.json',dict(training=entry,roles=bindings,counts=dict(counts),disputed=len(position['ls_id']),
              recovered=len(recovered),recovered_signed=len(repaired),configuration=sha(Path('gaia_only_comparison_20261203.json'))))


if __name__=='__main__':run()
