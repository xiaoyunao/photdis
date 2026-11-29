"""Recover independently selected members and the existing GD-1 production PDFs."""

import csv
import json
from pathlib import Path
import zipfile

import numpy as np

from photdis.stage1 import require_compute, tile_bounds
from photdis.v3.metrics import distance_summary
from unified_sample_production import histogram_cdf
from unified_sample_systems import PHOT, member_inputs
from unified_sample_training_pool import index
from photdis_closeout_common import (CFG, FROZEN, RESULT, atomic_npz, csv_rows, finish, read, sha, verified_input)

DEST = RESULT / "systems"
CLUSTER_PREFIX = {"M5":"NGC_5904","M13":"NGC_6205","M30":"NGC_7099","M92":"NGC_6341",
                  "NGC_6362":"NGC_6362"}
TRACK_DEG = np.arange(-50., 1, 2)
TRACK_MU = np.arange(-5., 6.001, .10)
WIDTHS = np.geomspace(.02,.8,32)


def nearby_partitions(ra, dec, margin=.005):
    p = FROZEN/"sample/partitions.json"
    marker = p.with_name("complete.json")
    files = json.loads(verified_input(p,marker,json.loads(marker.read_text())["partitions_sha256"]).read_text())
    for shard in files:
        if not shard["counts"]["sample"]:
            continue
        path = Path(shard["path"])
        key = path.parent.name.split("_",1)[1]
        l,b,h,t = tile_bounds(key+".fits")
        rn=np.mod(ra-l+margin,360.)
        if np.any((rn<=h-l+2*margin)&(dec>=b-margin)&(dec<=t+margin)):
            yield path, shard


def catalog_members(archive, prefix):
    keys=[n for n in archive.namelist() if n.startswith("catalogues/") and Path(n).stem.split("_")[:2]==prefix.split("_")]
    if len(keys)!=1:
        raise ValueError(f"Ambiguous external cluster table: {prefix}: {keys}")
    txt=archive.read(keys[0]).decode()
    records=[l.split() for l in txt.splitlines() if l.strip() and not l.startswith("#")]
    sid=np.asarray([int(r[0]) for r in records],dtype="i8")
    coords=np.asarray([[float(r[1]),float(r[2]),float(r[-1])] for r in records])
    order=np.argsort(sid)
    assert len(sid)==len(np.unique(sid))
    return sid[order], coords[order], keys[0]


def cluster_recovery(original, scales, historical):
    p=FROZEN.parent/"reference/vasiliev_baumgardt_2021_members.zip"
    groups=[]
    details=[]
    with zipfile.ZipFile(p) as a:
        for system,prefix in CLUSTER_PREFIX.items():
            raw, info, name=catalog_members(a,prefix)
            obs=info[:,2]>.9
            eligible=raw[obs]
            keep=[]
            for path,receipt in nearby_partitions(info[obs,0],info[obs,1]):
                t=read(path,("source_id",))
                j=np.flatnonzero(np.isin(t["source_id"],eligible))
                if not len(j):
                    continue
                x=read(verified_input(path,FROZEN/"sample/partitions.json",receipt["sha256"]),PHOT)
                part=dict(**{k:v[j] for k,v in x.items()}, partition=np.repeat(path.parent.name,len(j)),photo_row=j)
                keep.append(part)
            if not keep:
                raise ValueError(f"No S members in registered external cluster: {system}")
            t={key:np.concatenate([k[key] for k in keep]) for key in keep[0]}
            assert (t["TYPE"]==b"PSF").all() and len(t["source_id"])==len(np.unique(t["source_id"]))
            order=np.argsort(original["ls_id"])
            identity=index(original["ls_id"][order],t["ls_id"])
            known=identity>=0
            old=np.isin(original["ls_id"],t["ls_id"])
            old_system=original["system"]==system
            mu,sigma=scales[system]
            g,r=t["common_mag0"][:,:2].T
            if system=="NGC_6362":
                lower=(r-mu>=5)&(g-r>=.4)
            else:
                lower=(r-mu>=4.5)&(r-mu<=8)&(g-r>=.3)&(g-r<=.85)
            t.update(system=np.repeat(system,len(known)), mu=np.full(len(known),mu),
                     scale_common_sigma=np.full(len(known),sigma), inherited=known,
                     phase=np.where(lower,"lower_MS","other"),
                     p_member=info[index(raw,t["source_id"]),2], in_common_training=np.isin(t["source_id"],historical))
            groups.append(t)
            details.append(dict(system=system,published_external_rows=len(raw),qualified_p_gt_0p9=len(eligible),
                                external_S=len(known),retained_inherited=int(known.sum()),
                                added_external=int((~known).sum()),old_S=int(old_system.sum()),
                                old_S_not_recaptured=int((old_system&~old).sum()),original_table=name,
                                common_model_training_overlap=int(t["in_common_training"].sum())))
    return {k:np.concatenate([t[k] for t in groups]) for k in groups[0]}, details, sha(p)


def read_production(t, full=False):
    result=np.full((len(t["ls_id"]),5),np.nan)
    by_row={}
    n=len(t["ls_id"])
    for key in np.unique(t["partition"]):
        loc=np.flatnonzero(t["partition"]==key)
        path=FROZEN/"production/production"/key
        source=t["photo_row"][loc]
        state=read(path/"states.npz",("ls_id","TYPE","state","mu_quantiles"))
        np.testing.assert_array_equal(t["ls_id"][loc],state["ls_id"][source])
        assert (state["TYPE"][source]==b"PSF").all()
        result[loc]=state["mu_quantiles"][source]
        if full:
            j=state["state"][source]>0
            part=read(path/"histograms.npz",("row","ls_id","TYPE","mu_left","mass","bin_width"))
            a=np.searchsorted(part["row"],source[j])
            np.testing.assert_array_equal(part["ls_id"][a],t["ls_id"][loc[j]])
            assert (part["TYPE"][a]==b"PSF").all()
            for row, x in zip(loc[j],a):
                edge=part["mu_left"][x]+np.arange(part["mass"].shape[1]+1)*float(part["bin_width"])
                by_row[row]=edge,part["mass"][x]
    if full:
        assert len(by_row)==np.isfinite(result[:,2]).sum()
        assert len(by_row)==n
        edge,mass=map(np.stack,zip(*(by_row[i] for i in range(n))))
        return result,edge,mass
    return result


def clusters(t, production, old):
    tables=[]
    for system_i,name in enumerate(CLUSTER_PREFIX):
        rng=np.random.default_rng(CFG["bootstrap_seed"]+system_i)
        sigma_common=float(np.unique(t["scale_common_sigma"][t["system"]==name])[0])
        shared=rng.normal(0,sigma_common,CFG["bootstrap_replicates"])
        for selection, domain in (("raw_S",np.ones(len(production),bool)),("external_common_fit_disjoint",~t["in_common_training"])):
            base=(t["system"]==name)&domain
            for phase in ("all","lower_MS","other"):
                for lo,hi in zip((-np.inf,18,20,21,22),(18,20,21,22,23)):
                    take=base&((t["phase"]==phase) if phase!="all" else True)&(t["common_observed_r"]>=lo)&(t["common_observed_r"]<hi)
                    fit=distance_summary(production[take],t["mu"][take])
                    has=take&np.isfinite(production[:,2])
                    err=np.unique(t["scale_common_sigma"][has])
                    sigma=float(err[0]) if len(err)==1 else np.nan
                    delta=production[has,2]-t["mu"][has]
                    if len(delta):
                        sample=rng.choice(delta,(CFG["bootstrap_replicates"],len(delta)),replace=True)
                        lo95,hi95=np.quantile(np.median(sample,axis=1)-shared,[.025,.975])
                    else:
                        lo95,hi95=np.nan,np.nan
                    tables.append(dict(system=name,cohort=selection,phase=phase,role="development" if name=="M5" else "external_test",
                       r_low=lo,r_high=hi,admitted=int(take.sum()),inherited=int((take&t["inherited"]).sum()),
                       shared_scale_sigma=sigma,shared_bias_lower95=lo95,shared_bias_upper95=hi95,**fit))
    csv_rows(DEST/"cluster_sequence_statistics.csv",tables)
    atomic_npz(DEST/"cluster_figure_inputs.npz",**{k:t[k] for k in ("system","mu","scale_common_sigma","common_mag0","common_observed_r",
                              "phase","inherited","in_common_training","TYPE")},qrf=production,
               **{f"inherited_{k}":old[k] for k in ("system","mu","common_mag0","common_observed_r","phase","mu_qrf")})


def gd1(t, old):
    mark=FROZEN.parent/"v3_17/input/v4_Figure2_track_jarvis.fits"
    from astropy.io import fits
    from v3_18_members import MODULUS_CURVE
    verified_input(mark,"version-four frozen Jarvis distance track",MODULUS_CURVE)
    track=np.sort(fits.getdata(mark,1),order="phi1")
    names=track.dtype.names
    q,edges,p=read_production(t,full=True)
    ref=t["mu"]
    np.testing.assert_allclose(q,old["mu_qrf"][old["system"]=="GD-1"],rtol=0,atol=1e-6)
    d=10**((q[:,2]-ref)/5)
    n=len(d)
    broad=histogram_cdf(edges,p,15.)-histogram_cdf(edges,p,10+5*np.log10(5))
    probs=np.stack([histogram_cdf(edges,p,ref+x) for x in TRACK_MU],axis=1)
    density=np.diff(probs,axis=1)
    x=t["phi1"]
    columns=np.digitize(x,TRACK_DEG)-1
    delta=q[:,2]-ref
    bins=[]
    output={}
    for group in ("thin","cocoon","all"):
        g=(t["group"]==group) if group!="all" else np.ones(n,bool)
        hills=np.array([density[g&(columns==k)].sum(axis=0) for k in range(len(TRACK_DEG)-1)])
        overflow=1.-density.sum(axis=1)
        output[group+"_mass"]=hills
        output[group+"_counts"]=np.bincount(columns[g],minlength=len(TRACK_DEG)-1)
        output[group+"_overflow"]=np.bincount(columns[g],weights=overflow[g],minlength=len(TRACK_DEG)-1)
        for lo,hi in [(-np.inf,np.inf),*zip((-40,-30,-20),(-30,-20,-10))]:
            use=g&(x>=lo)&(x<hi)
            if not use.any():
                continue
            for window in sorted([*WIDTHS,.1]):
                lower,upper=ref+5*np.log10(1-window),ref+5*np.log10(1+window)
                narrow=histogram_cdf(edges,p,upper)-histogram_cdf(edges,p,lower)
                hh=(d>=1-window)&(d<=1+window)
                bs=(q[:,2]>=10+5*np.log10(5))&(q[:,2]<15)
                bins.append(dict(group=group,phi_lo=lo,phi_hi=hi,n=int(use.sum()),relative_window=window,
                    broad_hard=int((bs&use).sum()),broad_pdf=broad[use].sum(),
                    narrow_hard=int((hh&use).sum()),narrow_pdf=narrow[use].sum(),
                    median_delta_mu=np.median(delta[use]),nmad_delta_mu=1.4826*np.median(abs(delta[use]-np.median(delta[use]))),
                    plot_overflow_mass=overflow[use].sum()))
    csv_rows(DEST/"gd1_distance_windows.csv",bins)
    atomic_npz(DEST/"gd1_figure_inputs.npz",phi_edges=TRACK_DEG,delta_mu_edges=TRACK_MU,**output,
               phi1=x,mu_track_for_source=ref,reference_track_longitude=track["phi1"],reference_track_keys=np.array(names),
               group=t["group"],qrf_mu=q,reference_mu_low=5*np.log10(.9),reference_mu_high=5*np.log10(1.1))
    archive=FROZEN.parent/"v3_17/input/v4_Table7_all.fits"
    from v3_17_members import TABLES
    z=fits.getdata(verified_input(archive,"frozen Jarvis Table 7",TABLES[archive.name]),1)
    sort=np.argsort(z["SOURCE_ID"])
    member=index(z["SOURCE_ID"][sort],t["source_id"])
    assert (member>=0).all()
    cross=z[sort[member]]
    np.testing.assert_array_equal(t["group"],np.where(cross["P_THIN"]>.5,"thin",np.where(cross["P_COCOON"]>.5,"cocoon","other")))
    csv_rows(DEST/"gd1_membership_evidence.csv",[
        dict(ls_id=int(t["ls_id"][i]),source_id=int(t["source_id"][i]),TYPE="PSF",group=t["group"][i],
        phi1=float(x[i]),p_thin=float(cross["P_THIN"][i]),p_cocoon=float(cross["P_COCOON"][i]),
        reference_modulus=float(ref[i]),qrf_modulus=float(q[i,2]),production_pdf_5_10=float(broad[i])) for i in range(n)])
    return dict(table7=sha(archive),track=sha(mark))


def run():
    DEST.mkdir(parents=True,exist_ok=True)
    old_path=FROZEN/"systems/member_distances.npz"
    old=read(old_path)
    t=member_inputs()
    np.testing.assert_array_equal(t["ls_id"],old["ls_id"])
    source=FROZEN/"model/freeze.json"
    model=json.loads(source.read_text())
    tp=FROZEN/"training"/(model["selected"]+".npz")
    train=read(tp,("identity",))["identity"]
    scales={name:(np.median(t["mu"][t["system"]==name]),np.median(t["scale_common_sigma"][t["system"]==name])) for name in CLUSTER_PREFIX}
    cluster,recovery,digest=cluster_recovery(t,scales,train)
    csv_rows(DEST/"cluster_membership_recovery.csv",recovery)
    clusters(cluster,read_production(cluster),old)
    m=t["system"]=="GD-1"
    bind=gd1({k:a[m] for k,a in t.items()},old)
    finish("systems",dict(original_membership=sha(FROZEN/"systems/roster.json"),
           original_distances=sha(old_path),common_training_file=sha(tp),cluster_archive=digest,**bind),
           ["External cluster admission is original Vasiliev-Baumgardt Gaia membership probability >0.9 joined by exact Gaia identity to S.",
            "Cluster bias intervals resample member measurements and draw one shared distance scale per system.",
            "M5 remains development. Newly recovered common-fit members are flagged and excluded from the independent statistics.",
            "GD-1 uses the same inherited, S-admitted Jarvis members with P(thin) or P(cocoon) >0.5, and the full production histograms."])


if __name__=="__main__":
    require_compute()
    run()
