"""Replay the fixed held-out same-star seam and inspect its low-luminosity tail."""

import argparse
import csv
import json

import numpy as np
from scipy.spatial import cKDTree

from photdis.gaia import join_gaia
from photdis.stage1 import hash_ids, require_compute
from photdis.unified_photometry import magnitudes, observed_r, to_common
from unified_sample_calibration import unit
from unified_sample_model import model_inputs, predict_batches
from unified_sample_production import histogram_cdf, load_freeze
from unified_sample_references import GAIA_ROOT
from unified_sample_training_pool import index
from photdis_closeout_common import CFG, FROZEN, R, RESULT, atomic_npz, block_draws, csv_rows, finish, interval, read, sha, validation, verified_input
from photdis_closeout_systems import nearby_partitions

DEST=RESULT/"seam"
FIELDS=("TYPE","flux","flux_ivar","mw_transmission")


def pair_inputs(transform):
    p=FROZEN/"calibration/fit"
    fits=p/"complete.json"
    a=p/"pairs.npz"
    mark=json.loads(fits.read_text())
    with np.load(verified_input(a,fits,mark["outputs"][a.name]),allow_pickle=False) as archive:
        choose=archive["role"]==3
        keys=("north_owner","north_ls_id","south_ls_id","block","RA","DEC","same_gaia")
        t={k:archive[k][choose] for k in (*keys,*(f"{side}_{k}" for side in ("north","south") for k in FIELDS))}
    nmag=to_common(magnitudes(t["north_flux"],t["north_mw_transmission"]),transform[0])
    smag=magnitudes(t["south_flux"],t["south_mw_transmission"])
    rn=observed_r(nmag,t["north_mw_transmission"])
    rs=observed_r(smag,t["south_mw_transmission"])
    sid=np.where(t["north_owner"],t["north_ls_id"],t["south_ls_id"])
    both=(rn<23)&(rs<23)
    admitted=[]
    for path, shard in nearby_partitions(t["RA"][both], t["DEC"][both]):
        a=read(path,("ls_id",))["ls_id"]
        admitted.extend(a[np.isin(a,sid[both])])
    present=np.isin(sid,admitted)
    assert present.sum()==121462
    from unified_sample_model import CFG as model_cfg
    predicted=[]
    for lo,hi in zip(R[:-1],R[1:]):
        pre=np.flatnonzero((rn<23)&(rs>=lo)&(rs<hi))
        order=np.argsort(hash_ids(sid[pre]+model_cfg["train_seed"]))[:768]
        predicted.extend(pre[order][present[pre[order]]])
    subset=np.asarray(predicted)
    return t,sid,nmag,smag,rn,rs,subset,present,sha(fits)


def fitted_seam(p,sid,model,transform,rows,workers,different=None):
    output=[]
    for name in ("north","south"):
        x={k:p[f"{name}_{k}"][rows].copy() for k in FIELDS}
        assert np.all(x["TYPE"]==b"PSF")
        if different is not None:
            x.update(different[name])
        x.update(identity=sid[rows],ls_id=sid[rows],north=np.full(len(rows),name=="north"))
        output.append(predict_batches(model,x,transform,workers))
    n,s=output
    loc,i,j=np.intersect1d(n["index"],s["index"],return_indices=True)
    return rows[loc],n["mu"][i,2]-s["mu"][j,2]


def seam(workers):
    model,transform,freeze=load_freeze()
    t,sid,n,s,rn,r,registered,present,binding=pair_inputs(transform)
    used,delta=fitted_seam(t,sid,model,transform,registered,workers)
    orig=FROZEN/"validation/independent_distance_seam.csv"
    with orig.open() as f:
        for rec in csv.DictReader(f):
            useful=(r[used]>=float(rec["r_lower"]))&(r[used]<float(rec["r_upper"]))
            assert useful.sum()==int(rec["n"])
            np.testing.assert_allclose(np.median(delta[useful]),float(rec["median_mu_seam"]),atol=1e-10,rtol=0)
    block=t["block"]
    colour=s[:,0]-s[:,1]
    snr={name:np.min(t[f"{name}_flux"]*np.sqrt(t[f"{name}_flux_ivar"]),axis=1) for name in ("north","south")}
    phot=s-n
    rows=[]
    for lo,hi in zip(R[:-1],R[1:]):
        mask=(r>=lo)&(r<hi)
        reports=[("all","all",np.ones(len(r),bool)),("boundary","within 0.2 mag",np.maximum(r,rn)>=22.8),
                 ("boundary","farther than 0.2 mag",np.maximum(r,rn)<22.8)]
        for key, boundaries, vals in (("colour",[-np.inf,.35,.65,1.,1.4,np.inf],colour),
               *((f"{side}_min_snr",[5.,7.5,12.,20.,np.inf],sample) for side,sample in snr.items())):
            for a,b in zip(boundaries[:-1],boundaries[1:]):
                reports.append((key,f"{a:g}:{b:g}",(vals>=a)&(vals<b)))
        reports.extend(("sky_block",str(x),block==x) for x in np.unique(block[present]))
        for name,lab,g in reports:
            for scope,idx,arr in (("distance",used,delta[:,None]),("photometry",np.flatnonzero(present),phot[present])):
                good=(mask&g)[idx]
                if not good.any():
                    continue
                labels,inv,draws=block_draws(block[idx[good]])
                for i,band in enumerate(("mu",) if scope=="distance" else ("g","r","z")):
                    values=arr[good,i]
                    center=np.median(values)
                    if len(labels)>1:
                        draws_med=[np.median(np.repeat(values,a[inv])) for a in draws]
                        low,high=interval(draws_med)
                    else:
                        low,high=np.nan,np.nan
                    rows.append(dict(scope=scope,band=band,statistic=name,stratum=lab,r_lower=lo,r_upper=hi,
                      n=len(values),blocks=len(labels),median=center,nmad=1.4826*np.median(abs(values-center)),
                      lower95=low,upper95=high))
    bright=used[(r[used]>=18)&(r[used]<20)&(np.minimum(snr["north"],snr["south"])[used]>=20)]
    faint=used[(r[used]>=22)&(r[used]<23)]
    rng=np.random.default_rng(CFG["bootstrap_seed"])
    dist,ix=cKDTree(colour[bright,None]).query(colour[faint,None])
    target=faint[dist<=.10]
    source=bright[ix[dist<=.10]]
    factor=10**(-.4*(r[target]-r[source]))
    response=[]
    baseline=dict(zip(used,delta))
    for rep in range(4):
        input_data={}
        all_band=np.ones(len(target),bool)
        boundary=np.ones(len(target),bool)
        for name in ("north","south"):
            iv=t[f"{name}_flux_ivar"][target].copy()
            synthetic=t[f"{name}_flux"][source]*factor[:,None]+rng.normal(size=iv.shape)/np.sqrt(iv)
            input_data[name]=dict(flux=synthetic, flux_ivar=iv)
            all_band &= (synthetic*np.sqrt(iv)>=5).all(axis=1)
            mag=magnitudes(synthetic,t[f"{name}_mw_transmission"][source])
            common=to_common(mag,transform[0]) if name=="north" else mag
            boundary &= observed_r(common,t[f"{name}_mw_transmission"][source])<23
        pseudo={f"{side}_{key}":t[f"{side}_{key}"][source] for side in ("north","south") for key in FIELDS}
        predicted,v=fitted_seam(pseudo,sid[source],model,transform,np.arange(len(source)),workers,input_data)
        for scope, sel in (("pdf_support",np.ones(len(predicted),bool)),("plus_snr",all_band[predicted]),
                            ("plus_snr_and_common_r",all_band[predicted]&boundary[predicted])):
            for k,value in zip(predicted[sel],v[sel]):
                response.append(dict(realization=rep,selection=scope,
                    baseline_id=int(sid[source[k]]),noise_donor_id=int(sid[target[k]]),
                    donor_south_r=r[target[k]],color_difference=colour[source[k]]-colour[target[k]],
                    donor_block=int(block[target[k]]),baseline_mu_seam=baseline[source[k]],simulated_mu_seam=value))
    csv_rows(DEST/"seam_strata.csv",rows)
    csv_rows(DEST/"seam_noise_replay.csv",response)
    atomic_npz(DEST/"seam_figure_inputs.npz",phot_r=r[present],phot_colour=colour[present],phot_delta=phot[present],
           phot_sky=block[present],r=r[used],colour=colour[used],delta=delta,north_r=rn[used],block=block[used])
    return binding,sha(orig)


def tail():
    keys=("TYPE","ls_id","qrf","simple","historical","supported_rows","qrf_mass","qrf_mu_edges")
    t,z=validation(keys)
    r=t["common_observed_r"]
    chosen=(r>=20)&(r<21)&t["gaia_geometry_quality"]&np.isfinite(z["qrf"][:,2])
    same=chosen&np.isfinite(z["historical"][:,2])&np.isfinite(z["simple"][:,2])
    target=np.flatnonzero(same)
    assert len(target)==47 and t["north"][target].sum()==38
    comparison=np.flatnonzero(chosen&~same)
    m=t["common_mag0"]
    col=m[:,:2]-m[:,1:]
    controls=[]
    for b in (False,True):
        j=comparison[t["north"][comparison]==b]
        i=target[t["north"][target]==b]
        a=np.column_stack((r,col))/[.3,.3,.3]
        _,order=cKDTree(a[j]).query(a[i],k=min(3,len(j)))
        controls.extend(j[order].ravel())
    best=np.unique(controls)
    candidates=np.r_[target,best]
    gaia=join_gaia(t["identity"][candidates],GAIA_ROOT)
    gmu=t["gaia_mu"][candidates]
    ra,dec=gaia["ra"],gaia["dec"]
    sra,sdec=t["RA"][candidates],t["DEC"][candidates]
    def angular(p,q):
        return np.rad2deg(2*np.arcsin(np.minimum(np.linalg.norm(unit(p,q)-unit(sra,sdec),axis=1)/2,1.)))*3600
    seps=angular(ra,dec)
    cos=np.cos(np.deg2rad(dec))
    def motion(epoch):
        dt=epoch-gaia["ref_epoch"]
        return angular(ra+dt*gaia["pmra"]/cos/3.6e6,dec+dt*gaia["pmdec"]/3.6e6)
    bounds=np.minimum.reduce([seps,*[motion(y) for y in (2010.,2015.5,2020.,2025.)]])
    freeze=json.loads((FROZEN/"model/freeze.json").read_text())
    training=FROZEN/"training"/f'{freeze["selected"]}.npz'
    model_train=read(training,("common_mag0","label_mu","reference_weight"))
    value=model_train["common_mag0"]
    train_xy=value[:,:2]-value[:,1:]
    mg=value[:,0]-model_train["label_mu"]
    near,k=cKDTree(train_xy).query(col[candidates],k=128)
    j=index(z["supported_rows"],candidates)
    assert (j>=0).all()
    pdf=histogram_cdf(z["qrf_mu_edges"][j],z["qrf_mass"][j],gmu+.5)-histogram_cdf(z["qrf_mu_edges"][j],z["qrf_mass"][j],gmu-.5)
    model,_,_=load_freeze()
    leaf_probability,_=model.distribution(col[candidates])
    mg0=m[candidates,0]-gmu
    bins=np.broadcast_to(model.edges,(len(candidates),len(model.edges)))
    local_leaf=histogram_cdf(bins,leaf_probability,mg0+.5)-histogram_cdf(bins,leaf_probability,mg0-.5)
    typical_leaf=model.centers[np.argmax(leaf_probability,axis=1)]
    ratio=10**((z["qrf"][candidates,2]-gmu)/5)
    G=gaia["phot_g_mean_mag"]
    M_G=G-gmu
    M_g=m[candidates,0]-gmu
    table=[]
    for a,i in enumerate(candidates):
        a0=col[i]
        w=model_train["reference_weight"][k[a]]
        close=abs(mg[k[a]]-M_g[a])<=.5
        table.append(dict(arm="47_common" if a<len(target) else "near_colour_r_controls",ls_id=int(t["ls_id"][i]),
            source_id=int(t["identity"][i]),TYPE="PSF",north=bool(t["north"][i]),r=r[i],gr=a0[0],rz=a0[1],
            gaia_geometry_mu=gmu[a],gaia_ruwe=gaia["ruwe"][a],gaia_plx_snr=t["gaia_parallax_corrected"][i]/t["gaia_parallax_error"][i],
            gaia_duplicated=bool(gaia["duplicated_source"][a]),gaia_match=bool(gaia["gaia_match"][a]),
            separation_native_arcsec=seps[a], tested_epoch_min_sep_arcsec=bounds[a],
            pmra=gaia["pmra"][a],pmdec=gaia["pmdec"][a],gaia_epoch=gaia["ref_epoch"][a],
            gaia_g=G[a],gaia_bp_rp=gaia["bp_rp"][a],coordinate_provenance="catalogue LS minus Gaia; entries may share Gaia astrometry",
            gaia_abs_g_observed=M_G[a], LS_Mg_dered=M_g[a],LS_g_dered_minus_gaia_g=m[i,0]-G[a],
            qrf_distance_ratio=ratio[a],qrf_probability_within_half_mag=pdf[a],
            nominal_colour_leaf_probability_within_half_mag=local_leaf[a],nominal_colour_leaf_modal_Mg=typical_leaf[a],
            nearest_training_distance_color=near[a,0],nearest128_mg_min=mg[k[a]].min(),
            nearest128_mg_max=mg[k[a]].max(),nearest128_within_half_mag=int(close.sum()),
            nearest128_weight_within_half_mag=w[close].sum()/w.sum()))
    csv_rows(DEST/"gaia_low_luminosity_audit.csv",table)
    return sha(training)


def run(workers,tail_only=False):
    DEST.mkdir(parents=True,exist_ok=True)
    if tail_only:
        document=json.loads((DEST/"complete.json").read_text())
        b,a=(document["inputs"][k] for k in ("calibration","original_seam"))
    else:
        b,a=seam(workers)
    training=tail()
    finish("seam",dict(calibration=b,original_seam=a,training=training,validation=sha(FROZEN/"validation/complete.json")),
           ["North minus south for distance modulus; south minus transformed north for measured photometry.",
            "The noise test applies both native noise distributions and the original frozen model to matched bright same-star colours.",
            "The 47-source cohort is replayed; Gaia absolute magnitude and colour show luminosity evidence. Gaia-versus-LS positions at tested epochs are diagnostics, not measured per-source LS epochs."])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--tail-only",action="store_true")
    args=parser.parse_args()
    require_compute()
    run(args.workers,args.tail_only)
