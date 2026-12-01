"""Audit the three predeclared HUGS anchors and rebin the individual GD-1 PDFs."""
import argparse
import csv
import json
from pathlib import Path
import zipfile

import joblib
import numpy as np
from scipy.spatial import cKDTree

from photdis.stage1 import require_compute
from photdis_closeout_common import CFG, FROZEN, atomic_npz, csv_rows, read, sha, verified_input
from photdis_closeout_systems import WIDTHS, catalog_members, nearby_partitions, read_production
from unified_sample_calibration import unit
from unified_sample_production import histogram_cdf
from unified_sample_systems import PHOT, member_inputs
from v2_0_common import save_json

ROOT = FROZEN.parent / "photdis_final_v2"
DEST = ROOT / "systems"
INPUTS = ROOT / "inputs"
NAMES = ("NGC_5466", "NGC_5053", "NGC_5024")


def angle(a):
    return 3600 * np.rad2deg(2 * np.arcsin(np.clip(a / 2, 0, 1)))


def chord(arcsec):
    return 2 * np.sin(np.deg2rad(arcsec / 7200))


def region_photo(ra, dec):
    items = []
    for path, receipt in nearby_partitions(ra, dec):
        t = read(verified_input(path, FROZEN/"sample/partitions.json", receipt["sha256"]), (*PHOT, "sky_role"))
        local = ((t["RA"] >= ra.min()-.005) & (t["RA"] <= ra.max()+.005) &
                 (t["DEC"] >= dec.min()-.005) & (t["DEC"] <= dec.max()+.005))
        j = np.flatnonzero(local)
        if len(j):
            items.append(dict(**{k: t[k][j] for k in t}, partition=np.repeat(path.parent.name,len(j)), photo_row=j))
    t = {k: np.concatenate([x[k] for x in items]) for k in items[0]}
    assert np.all(t["TYPE"] == b"PSF") and len(np.unique(t["ls_id"])) == len(t["ls_id"])
    return t


def audit_roles(identities, photo_ids):
    training = FROZEN/"training"
    mark = training/"complete.json"
    receipt = json.loads(mark.read_text())
    registry = json.loads(verified_input(training/"registry.json",mark,receipt["registration_sha256"]).read_text())
    role_by_source, role_by_photo = {}, {}
    for entry in registry:
        t = read(entry["path"], ("identity", "ls_id", "source_id", "reference_role", "TYPE"))
        use = np.isin(t["source_id"], identities) | np.isin(t["ls_id"], photo_ids)
        if use.any():
            verified_input(entry["path"], training/"registry.json", entry["sha256"])
            assert np.all(t["TYPE"][use]==b"PSF")
            role_by_source.update(zip(t["source_id"][use], t["reference_role"][use]))
            role_by_photo.update(zip(t["ls_id"][use], t["reference_role"][use]))
    model = json.loads((FROZEN/"model/freeze.json").read_text())
    name = model["selected"]
    model_path = verified_input(FROZEN/"model"/(name+".joblib"), FROZEN/"model/freeze.json",
                                model["adopted_model_sha256"])
    roster_path = verified_input(training/(name+".npz"), FROZEN/"model/freeze.json",
                                 model["candidates"][name]["raw_roster_sha256"])
    roster = read(roster_path, ("source_id", "ls_id", "identity", "TYPE"))
    fitted_identity = joblib.load(model_path).training_identity
    assert np.all(roster["TYPE"] == b"PSF")
    np.testing.assert_array_equal(np.sort(roster["identity"]), np.sort(fitted_identity))
    return role_by_source, role_by_photo, roster


def use_states(t):
    state = np.zeros(len(t["ls_id"]),int)
    for partition in np.unique(t["partition"]):
        pick = t["partition"] == partition
        j = t["photo_row"][pick]
        data = read(FROZEN/"production/production"/partition/"states.npz", ("ls_id", "TYPE", "state"))
        np.testing.assert_array_equal(data["ls_id"][j],t["ls_id"][pick])
        assert np.all(data["TYPE"][j] == b"PSF")
        state[pick] = data["state"][j]
    return state


def hugs_member_mask(membership_probability_percent):
    """Select published HUGS membership above ninety percent."""
    value = np.asarray(membership_probability_percent)
    return np.isfinite(value) & (value > 90.) & (value <= 100.)


def hugs(output, prior):
    output.mkdir(parents=True, exist_ok=True)
    provenance = json.loads((prior/"anchor_selection.json").read_text())
    with (prior/"anchor_matches.csv").open(newline="") as handle:
        previous = {(r["system"], int(r["hugs_row"]), int(r["ls_id"])): r for r in csv.DictReader(handle)}
    distances = {}
    for line in (INPUTS/"orbits_table.txt").read_text().splitlines():
        parts = line.split()
        if parts and parts[0] in NAMES:
            distances[parts[0]] = tuple(map(float, [*parts[1:3], *parts[5:7], parts[10], parts[12]]))
    p = FROZEN.parent/"reference/vasiliev_baumgardt_2021_members.zip"
    coverage, f606w, matches, overlap, geometry, cohort = [], [], [], [], [], {}
    diagnostic = {}
    source_files = {p.name: sha(p), "orbits_table.txt": sha(INPUTS/"orbits_table.txt")}
    with zipfile.ZipFile(p) as archive:
        known = {name: catalog_members(archive,name)[:2] for name in NAMES}
    for name,(ra0,dec0,d,e,pmra,pmdec) in distances.items():
        path = next(INPUTS.glob(f"*{name.lower().replace('_','')}*catalog-meth1.txt"))
        source_files[path.name] = sha(path)
        a = np.loadtxt(path, usecols=(20, 26, 32, 33, 34))
        membership_probability_percent = a[:,2]
        invalid = ~(np.isfinite(membership_probability_percent) & (membership_probability_percent >= 0)
                    & (membership_probability_percent <= 100))
        diagnostic[name] = dict(hugs_rows=len(a), missing_probability=int((membership_probability_percent == -1).sum()),
                                invalid_probability=int(invalid.sum()), selected_percent=int(hugs_member_mask(membership_probability_percent).sum()))
        photo = region_photo(a[:,3], a[:,4])
        # J2015 HUGS astrometry. Apply the published systemic motion for one year,
        # then use a fixed 0.30 arcsec radius covering residual LS epochs / PM.
        ra = a[:,3] + pmra / (3.6e6 * np.cos(np.deg2rad(a[:,4])))
        dec = a[:,4] + pmdec / 3.6e6
        xyz = unit(ra,dec)
        cat = cKDTree(unit(photo["RA"],photo["DEC"]))
        dst, idx = cat.query(xyz, k=2, distance_upper_bound=chord(.30))
        eligible = hugs_member_mask(membership_probability_percent)
        hit = eligible & np.isfinite(dst[:,0])
        multiple = np.zeros(len(a),bool)
        j = idx[hit,0]
        repeated = np.flatnonzero(np.bincount(j,minlength=len(photo["ls_id"]))>1)
        multiple[hit] = np.isfinite(dst[hit,1]) | np.isin(j,repeated)
        hud = cKDTree(xyz)
        contenders = hud.query_ball_point(unit(photo["RA"][j],photo["DEC"][j]),chord(.30))
        multiple[hit] |= np.array([len(q)!=1 for q in contenders],bool)
        close = hud.query_ball_point(xyz[hit], chord(1.0))
        blend = np.zeros(len(a),bool)
        # Flag a secondary within a typical LS PSF FWHM, with <2.5 mag contrast.
        for i, around in zip(np.flatnonzero(hit),close):
            neighbours = np.asarray(around)
            neighbours = neighbours[neighbours != i]
            blend[i] = np.any((a[neighbours,0]>0)&(a[neighbours,0] <= a[i,0]+2.5))
        usable = hit & ~multiple
        jj = idx[usable,0]
        t = {k: v[jj] for k,v in photo.items()}
        t["radial_arcmin"] = angle(np.linalg.norm(unit(t["RA"],t["DEC"])-unit(np.array([ra0]),np.array([dec0])),axis=1))/60
        t["blended"] = blend[usable]
        t["mu"] = np.full(len(jj),10+5*np.log10(d))
        t["scale_common_sigma"] = np.full(len(jj), (5/np.log(10))*e/d)
        t["state"] = use_states(t)
        cohort[name] = t
        geometry.append((name,a,eligible,hit,multiple,blend,photo,dst,idx,usable))
    if source_files != provenance["source_sha256"]:
        raise ValueError("HUGS sources differ from the frozen anchor receipt")
    frozen = {p:sha(FROZEN/p) for p in provenance["frozen"]}
    if frozen != provenance["frozen"]:
        raise ValueError("Production baseline differs from the frozen anchor receipt")
    gaia_known = np.concatenate([ids[info[:,2]>.9] for ids,info in known.values()])
    all_photo = np.concatenate([t["ls_id"] for t in cohort.values()])
    role, by_photo, roster = audit_roles(gaia_known, all_photo)
    selected = []
    outcomes = {}
    gates = []
    for name,a,eligible,hit,multiple,blend,photo,dst,idx,usable in geometry:
        t = cohort[name]
        roles = np.array([by_photo.get(x,-1) for x in t["ls_id"]],int)
        identity = np.where(t["source_id"] > 0, t["source_id"], -t["ls_id"])
        trained = np.isin(identity, roster["identity"])
        np.testing.assert_array_equal(trained, np.isin(t["ls_id"],roster["ls_id"]))
        main = ~t["blended"] & ~np.isin(roles,[0,1,2]) & ~trained
        t.update(main=main, role=roles, in_common_training=trained)
        r = t["common_observed_r"]
        faint = main & (t["state"]>0) & (r>=21) & (r<23)
        half_edges = np.arange(21,23.5,.5)
        counts = np.histogram(r[faint],half_edges)[0]
        d = distances[name][2]
        gate = bool(faint.sum()>=50 and np.max(counts)>=20)
        gates.append(dict(system=name, independent_r_ge_21_pdf=int(faint.sum()),
                          half_magnitude_counts=counts.tolist(), qualified=gate))
        if gate:
            selected.append((int(faint.sum()), float(r[faint].max()), d, name))
        ids, info = known[name]
        known_members = ids[info[:,2]>.9]
        in_fit = np.isin(known_members,roster["source_id"])
        known_roles = np.array([role.get(x,-1) for x in known_members])
        radii = np.array([angle(np.linalg.norm(unit(np.array([x]),np.array([y]))[0]
             - unit(np.array([distances[name][0]]), np.array([distances[name][1]]))[0]))/60
             for x,y in info[info[:,2]>.9,:2]])
        overlap.append(dict(system=name,known_gaia=len(known_members),fit_all_system=int(in_fit.sum()),
            fit_outside_2arcmin=int((in_fit&(radii>2)).sum()),known_cal=int((known_roles==0).sum()),
            known_train_role=int((known_roles==1).sum()),known_dev=int((known_roles==2).sum()),
            unique_cluster_S=len(r),cluster_S_excluded_role=int(np.isin(roles,[0,1,2]).sum()), actual_fit=int(trained.sum())))
        rr = np.full(len(a),np.nan)
        rr[hit] = photo["common_observed_r"][idx[hit,0]]
        bounds = [(-np.inf,np.inf),(-np.inf,18),(18,20),(20,21),(21,22),(22,23),(21,np.inf)]
        for (system, raw_row, old_id), old in previous.items():
            if system != name:
                continue
            if not eligible[raw_row]:
                reason = "membership_percent_at_or_below_90_or_invalid"
            elif not hit[raw_row]:
                reason = "no_S_positional_match"
            elif multiple[raw_row]:
                reason = "nonunique_positional_match"
            elif int(photo["ls_id"][idx[raw_row,0]]) != old_id:
                reason = "different_S_identity"
            else:
                reason = "unique"
            outcomes[(system, raw_row, old_id)] = reason
        for lo,hi in bounds:
            j=(r>=lo)&(r<hi)
            h=(rr>=lo)&(rr<hi)
            covered = r[j]
            color = t["common_mag0"][j,0]-t["common_mag0"][j,1]
            mr = t["common_mag0"][j,1]-t["mu"][j]
            # HST F606W is published for more members than LS r and has a different passband.
            f = (a[:,0]>0)&(a[:,0]>=lo)&(a[:,0]<hi)
            if (lo,hi) == bounds[0]:
                diagnostic[name]["unmatched_eligible_to_S"] = int((eligible & ~hit).sum())
            f606w.append(dict(system=name,HST_F606W_low=lo,HST_F606W_high=hi,
                             valid_F606W_and_probability_percent_gt_90=int((eligible & f).sum())))
            values = dict(source_total=int(j.sum()), source_with_pdf=int((j&(t["state"]>0)).sum()))
            values.update({f"registry_role_{k}":int((j&(roles==k)).sum()) for k in range(-1,5)})
            values.update({f"sky_role_{k}":int((j&(t["sky_role"]==k)).sum()) for k in range(4)})
            values.update({f"pdf_registry_role_{k}":int((j&(roles==k)&(t["state"]>0)).sum()) for k in range(-1,5)})
            values.update({f"pdf_sky_role_{k}":int((j&(t["sky_role"]==k)&(t["state"]>0)).sum()) for k in range(4)})
            coverage.append(dict(system=name,distance_kpc=d,sigma_kpc=distances[name][3],LS_r_low=lo,LS_r_high=hi,
                matched_S_candidates=int((hit&h).sum()), multiple=int((multiple&h).sum()),
                blended_unique=int((blend[usable]&j).sum()),unique_S=int(j.sum()),
                PDF=int((j&(t["state"]>0)).sum()),unblended_S=int((j&~t["blended"]).sum()),
                unblended_PDF=int((j&~t["blended"]&(t["state"]>0)).sum()),
                actual_fit_S=int((j&trained).sum()),actual_fit_PDF=int((j&trained&(t["state"]>0)).sum()),
                independent_unblended_S=int((main&j).sum()),
                independent_unblended_PDF=int((main&j&(t["state"]>0)).sum()),
                gr_min=min(color,default=np.nan),gr_max=max(color,default=np.nan),
                Mr_min=min(mr,default=np.nan),Mr_max=max(mr,default=np.nan),max_r=max(covered,default=np.nan),**values))
        for i,z in zip(np.flatnonzero(usable),range(len(r))):
            matches.append(dict(system=name,hugs_row=int(i),ls_id=int(t["ls_id"][z]),source_id=int(t["source_id"][z]),
                TYPE="PSF",membership_probability_percent=a[i,2],separation_arcsec=angle(dst[i,0]),blend=bool(t["blended"][z]),
                role=int(roles[z]),sky_role=int(t["sky_role"][z]),actual_fit=bool(trained[z]),r=r[z],F606W=a[i,0],
                radius_arcmin=t["radial_arcmin"][z],supported=bool(t["state"][z]),
                state=int(t["state"][z]),independent_unblended=bool(main[z])))
    names=[k[-1] for k in sorted(selected,reverse=True)[:2]]
    save_json(output/"anchor_selection.json",dict(chosen=names, ranking=sorted(selected,reverse=True)[:2], gates=gates,
        gate=provenance["gate"],match_arcsec=.30,blend_arcsec=1.,blend_f606w_contrast_mag=2.5,
        membership_probability_percent_min_exclusive=90., membership_probability_percent_max_inclusive=100.,
        hug_astrometric_epoch=2015.,match_comparison_epoch=2016.,source_sha256=source_files,
        frozen=frozen, original_unique_match_sha256=sha(prior/"anchor_matches.csv"),
        model_training_identity_matches_selected_roster=bool(len(roster["identity"])), diagnostics=diagnostic))
    csv_rows(output/"anchor_coverage.csv",coverage)
    csv_rows(output/"anchor_f606w_coverage.csv",f606w)
    csv_rows(output/"anchor_roles.csv",overlap)
    csv_rows(output/"anchor_matches.csv",matches)
    current = {(x["system"], x["hugs_row"], x["ls_id"]): x for x in matches}
    assert len(current) == len(matches)
    changes = []
    for key in sorted(current.keys() | previous.keys()):
        new, old = current.get(key), previous.get(key)
        old_values = {} if old is None else {
            "membership_probability_percent":float(old["probability"]), "r":float(old["r"]),
            "role":int(old["role"]), **{k:old[k]=="True" for k in ("blend","actual_fit","supported")},
        }
        fields = ("membership_probability_percent", "r", "role", "blend", "actual_fit", "supported")
        altered = [] if not (new and old) else [k for k in fields if old_values[k] != new[k]]
        reason = outcomes.get(key, "new_unique_association_after_candidate_pruning") if new is None or old is None else (
            "changed:" + ",".join(altered) if altered else "identity_and_original_fields_agree")
        changes.append(dict(system=key[0],hugs_row=key[1],ls_id=key[2],
            change="exited" if new is None else "entered" if old is None else "retained",
            reason=reason, **{"old_"+k:old_values.get(k) for k in fields},
            **{"new_"+k:(new[k] if new else None) for k in fields}))
    csv_rows(output/"anchor_match_changes.csv",changes)
    original_faint = [x for x in changes if x["old_supported"] and x["old_r"] is not None and 21<=x["old_r"]<23]
    assert len(original_faint) == 29
    csv_rows(output/"anchor_original_faint29.csv",original_faint)
    detail=[]
    for name in names:
        t=cohort[name]
        j=t["main"]&(t["state"]>0)
        q, edge, mass=read_production({k:v[j] for k,v in t.items()},full=True)
        mu=t["mu"][j]
        sigma=t["scale_common_sigma"][j][0]
        y=q[:,2]-mu
        m=histogram_cdf(edge,mass,mu+.5)-histogram_cdf(edge,mass,mu-.5)
        contain=(q[:,1]<=mu)&(mu<=q[:,3])
        rng=np.random.default_rng(CFG["bootstrap_seed"])
        common=rng.normal(0,sigma,384)
        r=t["common_observed_r"]
        for lo in np.arange(np.floor(r[t["main"]].min()*2)/2,23,.5):
            h=(r>=lo)&(r<lo+.5)
            for radial, member in (("all",np.ones(len(r),bool)),("inner",t["radial_arcmin"]<np.median(t["radial_arcmin"][j])),
                                   ("outer",t["radial_arcmin"]>=np.median(t["radial_arcmin"][j]))):
                s=(h&member)[j]
                n=int(s.sum())
                if n:
                    boot=np.median(rng.choice(y[s],(384,n),replace=True),axis=1)
                    qq=np.quantile(y[s],[.16,.5,.84])
                    detail.append(dict(system=name,r_low=lo,r_high=lo+.5,radial=radial,n=n,
                        admitted=int((t["main"]&h&member).sum()),q16=qq[0],median=qq[1],q84=qq[2],
                        nmad=1.4826*np.median(abs(y[s]-qq[1])),tail=np.mean(abs(y[s])>1),
                        containment=contain[s].mean(),within_half_mag_mass=m[s].mean(),
                        sampling_lo=np.quantile(boot,.025),sampling_hi=np.quantile(boot,.975),
                        scale_common_sigma=sigma,combined_lo=np.quantile(boot-common,.025),combined_hi=np.quantile(boot-common,.975)))
        atomic_npz(output/f"{name}_figure.npz",**t,qrf_rows=np.flatnonzero(j),qrf=q,edges=edge,mass=mass)
    if detail:
        csv_rows(output/"anchor_distance_statistics.csv",detail)
    print("anchor selection",names,flush=True)


def gd1():
    t=member_inputs()
    j=t["system"]=="GD-1"
    t={k:v[j] for k,v in t.items()}
    q,e,p=read_production(t,full=True)
    phi=np.arange(-40,-9,5)
    delta=np.round(np.arange(-3.2,3.21,.1),2)
    mu=t["mu"]
    cdf=np.stack([histogram_cdf(e,p,mu+v) for v in delta],axis=1)
    dens=np.diff(cdf,axis=1)
    window=np.sort(np.r_[WIDTHS,.1])
    r=10**((q[:,2]-mu)/5)
    h=np.column_stack([(r>=1-v)&(r<=1+v) for v in window])
    s=np.column_stack([histogram_cdf(e,p,mu+5*np.log10(1+v))-histogram_cdf(e,p,mu+5*np.log10(1-v)) for v in window])
    lo5=10+5*np.log10(5)
    broad=histogram_cdf(e,p,15.)-histogram_cdf(e,p,lo5)
    data=dict(phi_edges=phi,delta_edges=delta,window=window,phi1=t["phi1"],group=t["group"],TYPE=t["TYPE"])
    audit=[]
    for name, expected in (("thin",[20,10,12,20,52,38]),("cocoon",[5,18,17,18,36,16])):
        j=(t["group"]==name)&(t["phi1"]>=-40)&(t["phi1"]<-10)
        select=[j&(t["phi1"]>=a)&(t["phi1"]<b) for a,b in zip(phi[:-1],phi[1:])]
        count=np.array([g.sum() for g in select])
        np.testing.assert_array_equal(count,expected)
        density=np.stack([dens[g].sum(axis=0)/n/.1 for g,n in zip(select,count)])
        data[name+"_density"],data[name+"_counts"]=density,count
        data[name+"_hard"],data[name+"_soft"]=h[j].mean(axis=0),s[j].mean(axis=0)
        for i,g in enumerate(select):
            m=dens[g].sum()
            audit.append(dict(group=name,phi_lo=phi[i],phi_hi=phi[i+1],n=int(g.sum()),
                pdf_mass_display=m,pdf_mass_outside=g.sum()-m,hard_count_5_10=int(((q[:,2]>=lo5)&(q[:,2]<15)&g).sum()),
                pdf_mass_5_10=broad[g].sum(),narrow_10_percent_hard=h[g][:,window==.1].sum(),
                narrow_10_percent_pdf=s[g][:,window==.1].sum()))
    atomic_npz(DEST/"gd1_five_degree.npz",**data)
    csv_rows(DEST/"gd1_five_degree_audit.csv",audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hugs-only", action="store_true", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--prior", type=Path, required=True)
    options = parser.parse_args()
    require_compute()
    if options.output.resolve() == options.prior.resolve() or options.output.resolve() == DEST.resolve():
        parser.error("Use a separate directory for the corrected HUGS result")
    hugs(options.output, options.prior)
