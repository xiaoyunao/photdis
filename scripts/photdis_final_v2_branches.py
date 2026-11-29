"""Measure observable overlap and rare luminosity branch representation on fixed rosters."""
import csv
import json
import sys

import numpy as np
from scipy.spatial import cKDTree

from photdis.gaia import _read_healpix, join_gaia
from photdis.stage1 import require_compute
from photdis_closeout_common import FROZEN, atomic_npz, csv_rows, ess, read, sha, validation, verified_input
from unified_sample_calibration import unit
from unified_sample_production import histogram_cdf, load_freeze
from unified_sample_references import GAIA_ROOT
from unified_sample_training_pool import CHANNELS, index, selected_labels
from v2_0_common import save_json

DEST = FROZEN.parent / "photdis_final_v2/branches"
CALIPERS = np.array([.25,.10,.10])
GATE = dict(window_mag=.5, colour_halfwidth=.10, faint_branch_Mg_min=10., complement_Mg_max=9.,
            minimum_rare_train=30, minimum_rare_development=30, minimum_blocks=5,
            min_object_fraction_with_IPW_loss=.5, min_relative_IPW_loss=.5, n_trees=128,
            max_nmad_loss=.01, max_tail_loss=.005)


def colours(mag):
    return mag[:,:2]-mag[:,1:]


def mag_errors(t,j):
    x = t["flux"][j]
    e = t["flux_ivar"][j]
    sig = 2.5 / np.log(10) / (x*np.sqrt(e))
    return np.column_stack((sig[:,1],np.hypot(sig[:,0],sig[:,1]),np.hypot(sig[:,1],sig[:,2])))


def match(v, magerr, north, mg, rows, identity):
    baseline = mg <= GATE["complement_Mg_max"]
    pairs, users, checkpoint = [],{},[]
    for i in rows:
        offsets = v-v[i]
        support = np.all(np.abs(offsets)<=CALIPERS,axis=1)&(north==north[i])&(identity!=identity[i])&baseline
        options = np.flatnonzero(support)
        checkpoint.append((i,len(options)))
        if not len(options):
            continue
        # Scale by the observational calipers and prefer comparable photometric precision.
        error = np.log(np.maximum(magerr[options],.001)/np.maximum(magerr[i],.001))
        score = np.sum((offsets[options]/CALIPERS)**2,axis=1)+.05*np.sum(error**2,axis=1)
        j = options[np.argmin(score)]
        pairs.append((i,j,len(options)))
        users[j]=users.get(j,0)+1
    return pairs,users,checkpoint


def train_pool(offset):
    training=FROZEN/"training"
    p=training/"complete.json"
    receipt=json.loads(p.read_text())
    registry=json.loads(verified_input(training/"registry.json",p,receipt["registration_sha256"]).read_text())
    fields=("ls_id","TYPE","common_mag0","source_id","identity","sky_block","reference_role")
    labels=tuple(f"{name}_{key}" for name in CHANNELS for key in
                 ("geometry_quality" if name=="gaia" else "qualified","mu","sigma_mu"))
    pieces=[]
    for item in registry:
        t=read(verified_input(item["path"],training/"registry.json",item["sha256"]),(*fields,*labels))
        assert np.all(t["TYPE"]==b"PSF")
        code,mu,_=selected_labels(t,offset)
        j=np.isin(t["reference_role"],[1,2])&(code>=0)
        pieces.append(dict(**{k:t[k][j] for k in fields},label_source=code[j],label_mu=mu[j]))
    t={k:np.concatenate([p[k] for p in pieces]) for k in pieces[0]}
    assert (t["reference_role"]==1).sum()==receipt["full_training_eligible"]
    return t


def measure(t, reference_col, reference_M, name, output, hist, grid):
    mag=t["common_mag0"]
    colour=colours(mag)
    mg=mag[:,0]-t["label_mu"]
    w=t.get("reference_weight",np.ones(len(mg)))
    tree=cKDTree(colour)
    distinct=set()
    for i,color in enumerate(reference_col):
        near=np.asarray(tree.query_ball_point(color,GATE["colour_halfwidth"],p=np.inf),int)
        within=near[np.abs(mg[near]-reference_M[i])<=GATE["window_mag"]]
        if reference_M[i]>=GATE["faint_branch_Mg_min"]:
            distinct.update(within)
        weights=w[near]
        wh=w[within]
        source=t["label_source"][within]
        output.append(dict(target_index=i,layer=name,neighbours=len(near),branch_count=len(within),
          neighbour_weight=weights.sum(),branch_weight=wh.sum(),branch_probability=wh.sum()/weights.sum() if len(near) else np.nan,
          neighbour_ess=ess(weights),branch_ess=ess(wh),neighbour_blocks=len(np.unique(t["sky_block"][near])),
          branch_blocks=len(np.unique(t["sky_block"][within])),
          **{f"branch_{key}":int((source==j).sum()) for j,key in enumerate(CHANNELS)},
          **{f"branch_{key}_weight":float(wh[source==j].sum()) for j,key in enumerate(CHANNELS)}))
        hist[name][i]=np.histogram(mg[near],grid,weights=weights)[0]
    j=np.asarray(sorted(distinct),int)
    return dict(n=len(j),blocks=len(np.unique(t["sky_block"][j])))


def run():
    DEST.mkdir(parents=True,exist_ok=True)
    save_json(DEST/"candidate_gate_frozen.json",GATE)
    keys=("TYPE","ls_id","qrf","simple","historical","supported_rows","qrf_mass","qrf_mu_edges")
    data,z=validation(keys)
    r=data["common_observed_r"]
    inp=np.flatnonzero((r>=20)&(r<21)&data["gaia_geometry_quality"])
    t={k:v[inp] for k,v in data.items() if v.ndim and v.shape[0]==len(r)}
    qrf=z["qrf"][inp]
    supported=np.isfinite(qrf[:,2])
    old=supported&np.isfinite(z["historical"][inp,2])&np.isfinite(z["simple"][inp,2])
    assert (len(inp),supported.sum(),old.sum())==(447,292,47)
    mag=t["common_mag0"]
    xy=colours(mag)
    v=np.column_stack((r[inp],xy))
    gaia=join_gaia(t["identity"],GAIA_ROOT)
    _read_healpix.cache_clear()
    gmu=t["gaia_mu"]
    mg=mag[:,0]-gmu
    sig=mag_errors(data,inp)
    xyz=unit(t["RA"],t["DEC"])
    sep=[]
    for epoch in (2010.,2015.5,2016.,2020.,2025.):
        dt=epoch-gaia["ref_epoch"]
        ra=gaia["ra"]+dt*gaia["pmra"]/(3.6e6*np.cos(np.deg2rad(gaia["dec"])))
        dec=gaia["dec"]+dt*gaia["pmdec"]/3.6e6
        sep.append(7200*np.rad2deg(np.arcsin(np.clip(np.linalg.norm(unit(ra,dec)-xyz,axis=1)/2,0,1))))
    sep=np.asarray(sep)
    rows=np.flatnonzero(old)
    rare=np.flatnonzero(mg>=GATE["faint_branch_Mg_min"])
    pdfp=np.full(len(inp),np.nan)
    u=index(z["supported_rows"],inp[supported])
    assert np.all(u>=0)
    pdfp[supported]=histogram_cdf(z["qrf_mu_edges"][u],z["qrf_mass"][u],gmu[supported]+.5)-histogram_cdf(
                                z["qrf_mu_edges"][u],z["qrf_mass"][u],gmu[supported]-.5)
    freeze=json.loads((FROZEN/"model/freeze.json").read_text())
    trainfile=FROZEN/"training"/(freeze["selected"]+".npz")
    train=read(trainfile)
    assert (train["TYPE"]==b"PSF").all() and len(train["TYPE"])==291181
    model,_,_=load_freeze()
    p,_=model.distribution(xy)
    edges=np.broadcast_to(model.edges,(len(inp),len(model.edges)))
    leaf=histogram_cdf(edges,p,mg+.5)-histogram_cdf(edges,p,mg-.5)
    nearest=cKDTree(colours(train["common_mag0"])).query(xy[rows],k=128)[1]
    train_mg=train["common_mag0"][:,0]-train["label_mu"]
    assert np.median((abs(train_mg[nearest]-mg[rows,None])<=.5).sum(axis=1))==1
    identities=[]
    for i in range(len(inp)):
        identities.append(dict(index=i,ls_id=int(t["ls_id"][i]),source_id=int(t["identity"][i]),TYPE="PSF",
            old47=bool(old[i]),pdf=bool(supported[i]),north=bool(t["north"][i]),sky_block=int(t["sky_block"][i]),r=v[i,0],
            gr=v[i,1],rz=v[i,2],Mg=mg[i],gaia_abs_g=gaia["phot_g_mean_mag"][i]-gmu[i],
            gaia_g=gaia["phot_g_mean_mag"][i],gaia_bp_rp=gaia["bp_rp"][i],geometry_mu=gmu[i],
            LS_gaia_g=mag[i,0]-gaia["phot_g_mean_mag"][i],RUWE=gaia["ruwe"][i],duplicated=bool(gaia["duplicated_source"][i]),
            gaia_matched=bool(gaia["gaia_match"][i]),pmra=gaia["pmra"][i],pmdec=gaia["pmdec"][i],
            separation_2016_arcsec=sep[2,i],separation_min_epoch_arcsec=np.min(sep[:,i]),
            sigma_r=sig[i,0],sigma_gr=sig[i,1],sigma_rz=sig[i,2],n_sigma_neighbourhood_gr=.1/sig[i,1],
            n_sigma_neighbourhood_rz=.1/sig[i,2],dist_mu_delta=qrf[i,2]-gmu[i],mass_half_mag=pdfp[i],leaf_mass_half_mag=leaf[i]))
    csv_rows(DEST/"gaia_447_identities.csv",identities)
    pairing=[]
    summaries=[]
    for arm,cohort in (("historical47",rows),("Mg_ge_10",rare)):
        pairs,users,support=match(v,sig,t["north"],mg,cohort,t["identity"])
        summaries.append(dict(arm=arm,targets=len(cohort),targets_matched=len(pairs),controls=len(users),
            target_blocks=len(np.unique(t["sky_block"][cohort])),
            controls_blocks=len(np.unique(t["sky_block"][np.asarray(list(users),int)])),no_pdf_in_controls=sum(not supported[j] for j in users)))
        for i,j,n in pairs:
            delta=v[j]-v[i]
            pairing.append(dict(arm=arm,target_index=i,control_index=j,target_id=int(t["ls_id"][i]),
                control_id=int(t["ls_id"][j]),candidate_count=n,reuse=users[j],control_weight=1/users[j],
                target_sky_block=int(t["sky_block"][i]),control_sky_block=int(t["sky_block"][j]),north=bool(t["north"][i]),
                dr=delta[0],dgr=delta[1],drz=delta[2],delta_err_r=sig[j,0]-sig[i,0],
                delta_err_gr=sig[j,1]-sig[i,1],delta_err_rz=sig[j,2]-sig[i,2]))
        csv_rows(DEST/f"{arm}_caliper_availability.csv",[dict(target_index=i,available=n) for i,n in support])
    csv_rows(DEST/"match_summary.csv",summaries)
    if pairing:
        csv_rows(DEST/"caliper_pairs.csv",pairing)
    representation(t,xy,mg,old,supported,pdfp,leaf,p,train,trainfile,model,summaries)


def representation(t,xy,mg,old,supported,pdfp,leaf,p,train,trainfile,model,summaries):
    joint=np.flatnonzero(old | (mg>=GATE["faint_branch_Mg_min"]))
    pool=train_pool(json.loads((FROZEN/"training/scales.json").read_text())["offset_mu"])
    gw=np.arange(-18,32.5,.5)
    layers=("full_train","actual_train","IPW_train","development")
    histogram={k:np.zeros((len(joint),len(gw)-1)) for k in layers}
    diagnostics=[]
    roles={k:{g:v[pool["reference_role"]==role] for g,v in pool.items()} for k,role in (("full_train",1),("development",2))}
    roles["actual_train"]={k:v for k,v in train.items() if k!="reference_weight"}
    roles["IPW_train"]=train
    support={k:measure(roles[k],xy[joint],mg[joint],k,diagnostics,histogram,gw) for k in layers}
    for row in diagnostics:
        i=row["target_index"]
        row.update(target_index=int(joint[i]),ls_id=int(t["ls_id"][joint[i]]),old47=bool(old[joint[i]]),
                   Mg=mg[joint[i]],qrf_leaf_mass=leaf[joint[i]],qrf_predictive_mass=pdfp[joint[i]])
    csv_rows(DEST/"luminosity_representation.csv",diagnostics)
    freqs={k:np.array([x["branch_probability"] for x in diagnostics if x["layer"]==k]) for k in layers}
    reldrop=(freqs["full_train"]>0)&(freqs["IPW_train"]<freqs["full_train"]*(1-GATE["min_relative_IPW_loss"]))
    enough=(support["full_train"]["n"]>=GATE["minimum_rare_train"] and support["full_train"]["blocks"]>=GATE["minimum_blocks"]
           and support["development"]["n"]>=GATE["minimum_rare_development"] and support["development"]["blocks"]>=GATE["minimum_blocks"])
    loss=np.mean(reldrop[mg[joint]>=GATE["faint_branch_Mg_min"]])
    gate=bool(enough and loss>=GATE["min_object_fraction_with_IPW_loss"])
    atomic_npz(DEST/"luminosity_representation.npz",types=t["TYPE"][joint],target_index=joint,
               target_colours=xy[joint],true_Mg=mg[joint],histogram_edges=gw,model_edges=model.edges,leaf=p[joint],**histogram)
    save_json(DEST/"complete.json",dict(gaia_n=len(mg),supported=int(supported.sum()),historical47=int(old.sum()),
        rare_Mg_ge_10=int((mg>=GATE["faint_branch_Mg_min"]).sum()),matched=summaries,branch_support=support,branch_fraction_IPW_loss=loss,
        train_dev_support=enough,candidate_entry=gate,training_sha256=sha(trainfile),
        published_roster=sha(FROZEN/"validation/complete.json"),model_sha256=sha(FROZEN/"model/freeze.json"),
        outputs={p.name:sha(p) for p in DEST.iterdir() if p.name!="complete.json"}))
    print(support,loss,gate,flush=True)


if __name__=="__main__":
    require_compute()
    if sys.argv[1:]==["--resume-representation"]:
        with (DEST/"gaia_447_identities.csv").open() as source:
            rows=list(csv.DictReader(source))
        keys=("gr","rz","Mg","mass_half_mag","leaf_mass_half_mag")
        xy_mg=np.array([[float(row[k]) for k in keys] for row in rows])
        assert len(rows)==447 and all(row["TYPE"]=="PSF" for row in rows)
        t={"TYPE":np.repeat(b"PSF",len(rows)), "ls_id":np.asarray([int(r["ls_id"]) for r in rows],dtype=np.int64)}
        old=np.array([r["old47"]=="True" for r in rows])
        supported=np.array([r["pdf"]=="True" for r in rows])
        model,_,_=load_freeze()
        xy=xy_mg[:,:2]
        p,_=model.distribution(xy)
        freeze=json.loads((FROZEN/"model/freeze.json").read_text())
        trainfile=FROZEN/"training"/(freeze["selected"]+".npz")
        train=read(trainfile)
        with (DEST/"match_summary.csv").open() as source:
            summaries=[{k:int(v) if k!="arm" else v for k,v in row.items()} for row in csv.DictReader(source)]
        representation(t,xy,xy_mg[:,2],old,supported,xy_mg[:,3],xy_mg[:,4],p,train,trainfile,model,summaries)
    else:
        run()
