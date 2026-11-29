"""Evaluate the original deep-field calibration and actual classification domains."""

import json

from astropy.io import fits
import healpy as hp
import numpy as np
from scipy.special import logsumexp, ndtr

from photdis.stage1 import hash_ids, require_compute
from photdis.unified_photometry import magnitude_error, magnitudes, paired_measurement_covariance, to_common
from unified_sample_deep import SURVEY_FIELDS, inputs
from unified_sample_deep_distance import AB_MICROJY, BC, MIST, archived, fit_distance, hsc_dust_coefficients, mist_grid, mixture_quantiles
from unified_sample_training_pool import index, spec_payload
from photdis_closeout_common import (CFG, FROZEN, R, RESULT, atomic_npz, block_draws, csv_rows, finish,
                                    interval, read, sha, verified_input)

DEST = RESULT / "deep"
POPULATION = {"original": None, "disk": (9.70, .26, -.35, .40), "halo": (10.04, .13, -1.60, .35)}
BANDS = ("HSC-G", "HSC-R", "HSC-I", "HSC-Z", "HSC-Y")
RATE = np.log(10.) / 5


def projected_morphology(field, t):
    source, receipt = inputs(field)
    j = t["deep_row"]
    with fits.open(source, memmap=True) as f:
        raw = f[1].data
        assert np.array_equal(raw["ID"][j], t["deep_id"])
        cm = np.column_stack([raw[f"FLUX_CMODEL_{k}"][j] for k in BANDS])
        cme = np.column_stack([raw[f"FLUXERR_CMODEL_{k}"][j] for k in BANDS])
        compact = np.column_stack([raw[f"isCompact_{k}"][j] for k in BANDS]).astype(bool)
        missing = np.column_stack([raw[f"notObserved_{k}"][j] | raw[f"isNoData_{k}"][j] for k in BANDS])
        bad = np.column_stack([~raw[f"isClean_{k}"][j] | raw[f"hasBadPhotometry_{k}"][j] for k in BANDS])
        star, gal = (raw[k][j] for k in ("Likelihood-Log_star","Likelihood-Log"))
    flux = t["deep_flux_microjy"][:, :5]
    domain = t["outside_bright_star_mask"].astype(bool) & t["in_geometric_proxy"]
    usable = t["deep_quality"][:, :5] & (flux > 0) & np.isfinite(cm) & (cm > 0) & np.isfinite(cme) & (cme > 0)
    iv = domain & usable[:,2]
    full_morph = domain & usable.all(axis=1)
    # The publication uses all bands available to its two template families.
    template = np.isfinite(star) & np.isfinite(gal) & (np.minimum(star,gal)>-1.e10) & (star != -99.) & (gal != -99.)
    global_valid = full_morph & template
    np.testing.assert_array_equal(t["hsc_star"].astype(bool), t["hsc_compact"].astype(bool) & t["hsc_star_template"].astype(bool))
    r = t["common_observed_r"]
    rows = []
    for a,b in zip(R[:-1],R[1:]):
        g = (r>=a)&(r<b)
        def count(k):
            return int(np.count_nonzero(g & k))
        rows.append(dict(field=field, r_low=a,r_high=b,matched=int(g.sum()), outside_classification_footprint=count(~domain),
           i_compact=count(iv&compact[:,2]), i_extended=count(iv&~compact[:,2]), i_unknown=count(~iv),
           global_compact=count(full_morph&t["hsc_compact"]), global_extended=count(full_morph&~t["hsc_compact"]),
           unknown_five_band_morphology=count(~full_morph), stellar_label=count(global_valid&t["hsc_star"]),
           compact_nonstellar_template=count(global_valid&t["hsc_compact"]&~t["hsc_star"]),
           extended_valid_templates=count(global_valid&~t["hsc_compact"]), unknown_global_template_class=count(~global_valid),
           i_not_observed_or_no_data=count(domain&missing[:,2]), i_bad_clean_flags=count(domain&~missing[:,2]&bad[:,2]),
           i_bad_flux_or_cmodel=count(domain&~missing[:,2]&~bad[:,2]&~usable[:,2]),
           five_band_good_missing_template=count(full_morph&~template)))
    i_label = np.where(iv, np.where(compact[:,2],1,2),0)
    label = np.where(global_valid, np.where(t["hsc_star"],1,np.where(t["hsc_compact"],2,3)),0)
    return rows, i_label, label, receipt


def profile(field, ext, block):
    expectation, variance = ext["predicted_plx_mean"], ext["predicted_plx_variance"]
    y, error = ext["gaia_signed"], np.hypot(ext["gaia_error"], .015)
    support = ext["support"] & np.isfinite(y+error) & (error > 0)
    train, hold = support & ext["anchor"], support & ~ext["anchor"]
    cfg = CFG["hsc_profile"]
    delta = np.linspace(cfg["min_mu"],cfg["max_mu"],round((cfg["max_mu"]-cfg["min_mu"])/cfg["step_mu"])+1)
    factor = np.exp(-RATE*delta)
    v = error[train,None]**2 + variance[train,None]*factor**2
    res = (y[train,None]-expectation[train,None]*factor)/np.sqrt(v)
    nll = .5*np.log(v)+2.5*np.log1p(res**2/4)
    select = nll.mean(axis=0)
    labels, inv, draws = block_draws(block[train])
    sums = np.array([nll[inv==j].sum(axis=0) for j in range(len(labels))])
    boot = delta[np.argmin(draws@sums,axis=1)]
    candidate = delta[np.argmin(select)]
    lo,hi = np.quantile(boot,cfg["confidence_quantiles"])
    rows = [dict(field=field,shift_mu=k,calibration_mean_loss=x,loss_from_minimum=x-select.min(),
            n_calibration=int(train.sum()),blocks_calibration=len(labels)) for k,x in zip(delta,select)]
    info = dict(field=field,calibration_n=int(train.sum()),calibration_blocks=len(labels),heldout_n=int(hold.sum()),
                heldout_blocks=len(np.unique(block[hold])), candidate=candidate,candidate_q16=lo,candidate_q84=hi,
                at_lower_boundary=bool(candidate==delta[0]),at_upper_boundary=bool(candidate==delta[-1]),
                bootstrap_lower_boundary=float(np.mean(boot==delta[0])),bootstrap_upper_boundary=float(np.mean(boot==delta[-1])),
                finite_envelope=bool(delta[0]<lo<=candidate<=hi<delta[-1]))
    return rows, info, hold


def mixture_parallax(mu,sigma,weights,shift,p,e):
    x,w = np.polynomial.hermite.hermgauss(16)
    nodes = np.exp(RATE*(10 - mu[:,:,None] - shift - np.sqrt(2.)*sigma[:,:,None]*x))
    coefficients = weights[:,:,None]*w/np.sqrt(np.pi)
    arg = (p[:,None,None]-nodes)/e[:,None,None]
    prob = np.sum(coefficients*ndtr(arg),axis=(1,2))
    negative = np.sum(coefficients*ndtr(-nodes/e[:,None,None]),axis=(1,2))
    with np.errstate(divide="ignore"):
        score = logsumexp(np.log(coefficients)-arg**2/2,axis=(1,2))-np.log(np.sqrt(2*np.pi)*e)
    return np.column_stack((score,prob,negative))


def analyse_field(field, grid, prior, tags, extinction, spectra):
    folder = FROZEN/"deep"/field
    binding = folder/"complete.json"
    match = folder/"matched.npz"
    t = read(verified_input(match,binding,json.loads(binding.read_text())["products"][match.name]))
    assert (t["TYPE"] == b"PSF").all()
    r = t["common_observed_r"]
    e_marker = folder/"external_multicolour.json"
    e_meta = json.loads(e_marker.read_text())
    ext = read(verified_input(folder/"external_multicolour.npz",e_marker,e_meta["model_pdf_summary_sha256"]))
    order = np.argsort(t["ls_id"])
    loc = index(t["ls_id"][order],ext["ls_id"])
    assert (loc>=0).all()
    j = order[loc]
    block = hp.ang2pix(128,t["RA"],t["DEC"],nest=True,lonlat=True)
    anchor = (hash_ids(block+20261127)%3)==0
    np.testing.assert_array_equal(anchor[j],ext["anchor"])
    profiles, diagnostics, hold = profile(field,ext,block[j])
    colours, i_label, global_label, source_sha = projected_morphology(field,t)
    raw, raw_err = t["deep_flux_microjy"], t["deep_error_microjy"]
    valid = t["deep_quality"] & (raw>0)
    with np.errstate(divide="ignore",invalid="ignore"):
        mag = np.where(valid,AB_MICROJY-2.5*np.log10(raw),np.nan)
        sig = np.where(valid,(2.5/np.log(10))*raw_err/raw,np.nan)
    deep_dered = mag[:,:5] - t["EBV"][:,None]*extinction
    np.testing.assert_allclose(deep_dered[j,0]-deep_dered[j,2],ext["hsc_color_gi"],rtol=0,atol=1e-7)
    ls = magnitudes(t["flux"],np.ones_like(t["flux"]))
    le = magnitude_error(t["flux"],t["flux_ivar"])
    residual = np.full(ls.shape,np.nan)
    standardized = np.full(ls.shape,np.nan)
    for key,a in e_meta["photometry_models"].items():
        if "parameters" not in a:
            continue
        h = mag[:,[0,1,3]]
        x = (~anchor)&t["hsc_star"].astype(bool)&t["in_geometric_proxy"]&t["outside_bright_star_mask"].astype(bool)
        x &= (t["north"]==bool(int(key)))&np.isfinite(h).all(axis=1)
        residual[x] = ls[x] - to_common(h[x], np.asarray(a["parameters"]))
        cov = paired_measurement_covariance(sig[x][:,[0,1,3]],le[x],np.asarray(a["parameters"])[:,1])
        standardized[x] = residual[x]/np.sqrt(np.diagonal(cov,axis1=1,axis2=2))
    out = folder/"photdis_comparison.npz"
    c_meta = folder/"photdis_comparison.json"
    c_receipt = json.loads(c_meta.read_text())
    c = read(verified_input(out,c_meta,c_receipt["outputs"][out.name]))
    if "ls_id" not in c:
        raise ValueError(f"Missing deep comparator IDs: {out}")
    # The stored same-source pairing is independently verified against its external IDs.
    sorter = np.argsort(c["ls_id"])
    i = index(c["ls_id"][sorter],ext["ls_id"])
    qrf = np.full(len(j),np.nan)
    avail = i>=0
    ix = sorter[i[avail]]
    qrf[avail] = np.where(c["external_comparison_supported"][ix], c["qrf_mu"][ix,2],np.nan)
    stats, templates, heldout, anchors = [], [], [], []
    for label, settings in POPULATION.items():
        if settings is None:
            w = prior
        else:
            age,width,feh,err = settings
            prior_shift = np.exp(-.5*((tags[:,1]-age)/width)**2-.5*((tags[:,0]-feh)/err)**2)
            w = prior*prior_shift
            w /= w.sum()
        computed, f_mean, a_mean, fitscore = [], [], [], []
        for start in range(0,len(j),256):
            s = slice(start,start+256)
            a = j[s]
            mu,sigma,mass,chi = fit_distance(deep_dered[a],sig[a,:5],grid,w)
            mid = mixture_quantiles(mu,sigma,mass,0.)[:,2]
            computed.extend(mid)
            f_mean.extend(mass@tags[:,0])
            a_mean.extend(mass@tags[:,1])
            if label=="original":
                np.testing.assert_allclose(chi,ext["min_chi2"][s],rtol=0,atol=1e-7)
                ok = hold[s]
                if ok.any():
                    p,e = ext["gaia_signed"][s][ok],np.hypot(ext["gaia_error"][s][ok],.015)
                    both = np.stack([mixture_parallax(mu[ok],sigma[ok],mass[ok],delta,p,e) for delta in (0.,diagnostics["candidate"])],axis=1)
                    fitscore.extend(both)
        estimated,f_mean,a_mean = map(np.asarray,(computed,f_mean,a_mean))
        if label=="original":
            np.testing.assert_allclose(estimated[ext["support"]],ext["mu_quantiles"][ext["support"],2],atol=2e-6)
            fit = np.asarray(fitscore)
            bh, inv, draws = block_draws(block[j][hold])
            diff = fit[:,1,0]-fit[:,0,0]
            den = np.bincount(inv)
            ci = interval((draws@np.bincount(inv,weights=diff))/(draws@den))
            diagnostics.update(holdout_log_score_gain=float(diff.mean()),holdout_gain_lower95=ci[0],holdout_gain_upper95=ci[1],
                heldout_negative_observed=int((ext["gaia_signed"][hold]<0).sum()),
                heldout_negative_expected_raw=float(fit[:,0,2].sum()),heldout_negative_expected_candidate=float(fit[:,1,2].sum()))
            diagnostics["scale_supported"] = bool(diagnostics["finite_envelope"] and ci[0]>0)
            for k,a in enumerate(np.flatnonzero(hold)):
                heldout.append(dict(field=field,ls_id=int(ext["ls_id"][a]),block=int(block[j[a]]),
                    signed_parallax=ext["gaia_signed"][a],signed_error=ext["gaia_error"][a],
                    score_raw=fit[k,0,0],score_candidate=fit[k,1,0],pit_raw=fit[k,0,1],pit_candidate=fit[k,1,1],
                    prob_negative_raw=fit[k,0,2],prob_negative_candidate=fit[k,1,2]))
        templates.append((estimated,f_mean,a_mean))
        d = qrf-estimated
        for lo,hi in zip(R[:-1],R[1:]):
            for c_lo,c_hi in ((.45,1.5),(.45,.70),(.70,1.0),(1.,1.5)):
                g = (r[j]>=lo)&(r[j]<hi)&(ext["hsc_color_gi"]>=c_lo)&(ext["hsc_color_gi"]<=c_hi)&np.isfinite(d)
                if g.any():
                    center = np.median(d[g])
                    stats.append(dict(field=field,prior=label,r_low=lo,r_high=hi,gi_low=c_lo,gi_high=c_hi,n=int(g.sum()),
                        blocks=len(np.unique(block[j[g]])),median_qrf_minus_hsc=center,
                        nmad_qrf_minus_hsc=1.4826*np.median(abs(d[g]-center)),mean_template_feh=np.mean(f_mean[g]),
                        mean_template_log_age=np.mean(a_mean[g])))
        for channel, src in spectra.items():
            match = index(src["ls_id"],ext["ls_id"])
            select = np.flatnonzero((match>=0)&ext["support"]&~ext["anchor"])
            a = match[select]
            for key in ("usable_uncertainty","historical_quality"):
                if key in src:
                    use=src[key][a]
                    select,a=select[use],a[use]
            dist=src["distance_kpc"][a]
            good=np.isfinite(dist)&(dist>0)
            d=estimated[select[good]]-(10+5*np.log10(dist[good]))
            anchors.append(dict(field=field,prior=label,reference=channel,matched=int(good.sum()),
                                r_gt20=int((r[j[select[good]]]>=20).sum()),median_hsc_minus_reference=np.median(d) if len(d) else np.nan))
        good=ext["support"]&~ext["anchor"]&np.isfinite(ext["geometry_mu"])
        anchors.append(dict(field=field,prior=label,reference="gaia_geometry",matched=int(good.sum()),r_gt20=int((r[j[good]]>=20).sum()),
                            median_hsc_minus_reference=np.median(estimated[good]-ext["geometry_mu"][good]) if good.any() else np.nan))
    extra = np.column_stack((mag[:,5]-mag[:,0],deep_dered[:,0]-deep_dered[:,2],deep_dered[:,2]-deep_dered[:,4]))
    atomic_npz(DEST/f"{field}_figure_inputs.npz",r=r,residual=residual,standardized=standardized,
               i_label=i_label,global_label=global_label,extra_colours=extra,ext_r=r[j],ext_gi=ext["hsc_color_gi"],
               qrf_mu=qrf,prior_summaries=np.asarray(templates),selection=ext["anchor"],support=ext["support"])
    return profiles,diagnostics,colours,stats,heldout,anchors,{"match":sha(binding),"ext":sha(e_marker),"morphology":source_sha,"comparison":sha(c_meta)}


def run():
    DEST.mkdir(parents=True, exist_ok=True)
    mist,bc = archived(MIST),archived(BC)
    grid,prior,tags = mist_grid(mist)
    extinction = hsc_dust_coefficients(bc)
    spectra,sp,match,alternate=spec_payload()
    meta={"MIST":sha(mist),"bolometric_correction":sha(bc),"spectral_registry":sp,"spectral_matches":match,"alternate_ids":alternate}
    out=[]
    for field in SURVEY_FIELDS:
        *rows,bind=analyse_field(field,grid,prior,tags,extinction,spectra)
        out.append(rows)
        meta[field]=bind
        print(field,rows[1],flush=True)
    for i, name in enumerate(("fixed_scale_profile","scale_decisions","morphology_domains","prior_sensitivity","heldout_signed_parallax","external_distance_overlap")):
        rows = [p[i] for p in out] if i==1 else [x for p in out for x in p[i]]
        csv_rows(DEST/f"{name}.csv",rows)
    finish("deep",meta,["Table 6 of Desprez et al. gives microJy for PSF and cModel fluxes; AB uses 3631 Jy.",
          "Original HSC-only grizy model; u is used only for additional observed-colour diagnostics.",
          "Disk and halo priors are fixed sensitivities on the same phase-zero MIST grid.",
          "Disk age/metal abundance direction follows DOI 10.1093/mnras/stx1774 and DOI 10.1088/0004-637X/808/2/132; old halo direction follows DOI 10.1093/mnras/stz3537. Numerical widths are illustrative assumptions.",
          "A 0.04 mag per-band model term and 0.20 mag common to each fitted source are assumed in the likelihood."])


if __name__=="__main__":
    require_compute()
    run()
