"""Score, gate and deliver the registered advisor experiment without manuscript actions."""

import argparse
from importlib.metadata import version
import json
import os
import platform
from pathlib import Path

import numpy as np

from photdis.stage1 import require_compute
from photdis_advisor_models import BASE_MODELS, STRESS, receipt_read
from photdis_advisor_roster import CONFIG, PROTOCOL
from photdis_advisor_statistics import (MU_LAYER, P_NAMES, block_draws, chosen_refs, ess, evaluate, field_tables,
                                        interval, spatial_pdf, summarize, weighted_mid)
from photdis_closeout_common import FROZEN, atomic_npz, csv_rows, read, save_json, sha, verified_input
from unified_sample_population import phase_group
from unified_sample_production import histogram_cdf
from unified_sample_systems import member_inputs


def z_read(root,role,name,t):
    p=root/"predictions"/role/f"{name}.npz"
    marker=p.with_suffix(".json")
    r=json.loads(marker.read_text())
    z=read(verified_input(p,marker,r["sha256"]))
    np.testing.assert_array_equal(z["ls_id"],t["ls_id"])
    np.testing.assert_array_equal(z["TYPE"],t["TYPE"])
    return z


def old_predictions(role,t):
    if role=="development_fields":
        marker=FROZEN/"model/freeze.json"
        frozen=json.loads(marker.read_text())
        model=frozen["selected"]
        p=marker.with_name(f"{model}_development.npz")
        prior=read(verified_input(p,marker,frozen["candidates"][model]["development_pdf_sha256"]))
        ids,mu,mass,edges=(prior[k] for k in ("ls_id","mu","mass","mu_edges"))
        assert (prior["TYPE"]==b"PSF").all()
    else:
        marker=FROZEN/"validation/complete.json"
        p=marker.with_name("same_star_distances.npz")
        prior=read(verified_input(p,marker,json.loads(marker.read_text())["outputs"][p.name]),
                   ("supported_rows","ls_id","qrf_mass","qrf","qrf_mu_edges","TYPE"))
        j=prior["supported_rows"]
        assert (prior["TYPE"][j]==b"PSF").all()
        ids,mu,mass,edges=prior["ls_id"][j],prior["qrf"][j],prior["qrf_mass"],prior["qrf_mu_edges"]
    order=np.argsort(t["ls_id"])
    j=np.searchsorted(t["ls_id"][order],ids)
    valid=j<len(order)
    valid[valid] &= t["ls_id"][order[j[valid]]] == ids[valid]
    rows=order[j[valid]]
    supported=np.isin(t["ls_id"],ids)
    assert len(rows)==supported.sum()
    return dict(row=rows,mu=mu[valid],mass=mass[valid],mu_edges=edges[valid],supported=supported)


def coverage(root,models):
    rows=[]
    for role in ("training","development_fields","development_clusters","fixed_review_fields","fixed_review_clusters","coverage"):
        p,_=receipt_read(root,role)
        n=len(p["ls_id"])
        universe=np.ones(n,bool)
        r_bin=np.digitize(p["common_observed_r"],[18,20])
        w=p.get("weight",p["coverage_weight"] if role=="coverage" else np.ones(n))
        gaia=p["source_id"]>0
        g19=((p["MASKBITS"]>>19)&1)>0
        cluster=((p["MASKBITS"]>>13)&1)>0
        cuts={"all":universe,"gaia":gaia,"no_gaia":~gaia,"WISE_GAIA":g19,"not_WISE_GAIA":~g19,"CLUSTER":cluster,"not_CLUSTER":~cluster}
        if "system" in p:
            cuts.update({str(c):p["system"]==c for c in np.unique(p["system"])})
        for label,sub in cuts.items():
            for side,s in (("all",universe),("north",p["north"]),("south",~p["north"])):
                for mag,r in (("all",universe),("r<18",r_bin==0),("18–20",r_bin==1),("20–21",r_bin==2)):
                    mask=r&s&sub
                    q1,q12=p["q1"]&mask,p["q12"]&mask
                    total=float(w[mask].sum())
                    row=dict(role=role,domain=label,hemisphere=side,magnitude=mag,n=int(mask.sum()),weight=total,
                             ess=ess(w[mask]),q1=int(q1.sum()),q12=int(q12.sum()),q1_only=int((q1&~q12).sum()),
                             q1_fraction=w[q1].sum()/total if total else None,q12_fraction=w[q12].sum()/total if total else None,
                             q1_only_fraction=w[q1&~q12].sum()/total if total else None)
                    rows.append(row)
    p,_=receipt_read(root,"coverage")
    w=p["coverage_weight"]
    outputs={n:z_read(root,"coverage",n,p)["supported"] for n in models if n not in STRESS}
    entries=[]
    for name,mask in outputs.items():
        for side,s in (("all",np.ones(len(w),bool)),("north",p["north"]),("south",~p["north"])):
            for tag,k in (("all",s),("r<18",s&(p["common_observed_r"]<18)),("18–20",s&(p["common_observed_r"]>=18)&(p["common_observed_r"]<20)),
                          ("20–21",s&(p["common_observed_r"]>=20))):
                good=k&mask
                intersection=k&mask&outputs["C"]
                entries.append(dict(model=name,hemisphere=side,magnitude=tag,n=int(k.sum()),supported=int(good.sum()),
                                    weighted_fraction=w[good].sum()/w[k].sum(),common_with_C=int(intersection.sum()),
                                    optical_support_lost=int((k&outputs["C"]&~mask).sum())))
    for names, label in ((("C","M","CM"),"all_three_optical"),(("C","M","CM","CME"),"all_four_optical"),
                         (("W-C","W-C1","W-C12"),"all_three_WISE")):
        m=np.logical_and.reduce([outputs[n] for n in names])
        entries.append(dict(model=label,hemisphere="all",magnitude="all",n=len(w),supported=int(m.sum()),
                            weighted_fraction=w[m].sum()/w.sum(),common_with_C=int((m&outputs["C"]).sum())))
    return rows,entries


def optical_panels(p,m,*,base_only=False):
    allrows=np.ones(len(p["ls_id"]),bool)
    triple=m["C"]["supported"]&m["M"]["supported"]&m["CM"]["supported"]
    w_common=p["q12"]&m["W-C"]["supported"]&m["W-C1"]["supported"]&m["W-C12"]["supported"]
    result=[("C","M",triple,"optical_core"),("C","CM",triple,"optical_core"),("M","CM",triple,"optical_core"),
            ("CM","CME",allrows,"optical_errors"),("production_C","C",allrows,"production_context"),
            ("W-C","W-C1",w_common,"Q12"),("W-C","W-C12",w_common,"Q12"),("W-C1","W-C12",w_common,"Q12"),
            ("C","W-C",p["q12"],"Q12_training_context")]
    if "D" in m:
        result.extend([("C","D",allrows,"spatial"),("C","H",allrows,"spatial")])
    if not base_only:
        for k in range(1,5):
            if f"C-K{k}" in m:
                result.append((f"C-K{k}",f"CM-K{k}",triple,f"stress{k}"))
        if "Q1-C1" in m:
            result.extend([("Q1-C","Q1-C1",p["q1"],"Q1"),("Q1-C","Q1-C1",p["q1"]&~p["q12"],"Q1_only")])
        combined=next((k for k in ("Q12-CM1","Q12-CM12") if k in m),None)
        if combined:
            ir="W-C12" if combined.endswith("12") else "W-C1"
            same = p["q12"] & np.logical_and.reduce([m[name]["supported"] for name in ("W-C","Q12-CM",ir,combined)])
            result.extend([("Q12-CM",combined,same,"Q12_combined"),
                           ("W-C","Q12-CM",same,"Q12_combined_magnitude"),
                           (ir,combined,same,"Q12_combined_magnitude_after_WISE")])
    return result


def migration(t,refs,metrics,panels):
    result=[]
    population=phase_group(t)
    _,ix,draws=block_draws(t["sky_block"])
    weight=t["weight"].astype("f8")
    for base,cand,allowed,context in panels:
        if context.startswith("stress"):
            continue
        common=allowed&metrics[base]["supported"]&metrics[cand]["supported"]
        for ref in ("chosen","specdis","spdist","gaia"):
            r=refs[ref][:,0]
            valid=common&np.isfinite(r)
            ref_near=r<MU_LAYER[0]
            ref_mid=(r>=MU_LAYER[1])&(r<MU_LAYER[2])
            giant=population==3
            paired = {}
            for model in (base,cand):
                mod=metrics[model]
                q=mod["score"][ref][:,1]+r
                shells=mod["shells"]
                for channel,numerator,denominator in (
                    ("giant_ref_5_10_to_pred_lt2",shells[:,0],(ref_mid&giant).astype(float)),
                    ("ref_lt2_to_pred_ge5",shells[:,2]+shells[:,3], ref_near.astype(float)),
                    ("ref_lt2_to_pred_5_10",shells[:,2],ref_near.astype(float)),
                    ("ref_lt2_to_pred_ge10",shells[:,3],ref_near.astype(float)),
                    ("pred_5_10_from_ref_5_10",ref_mid.astype(float),shells[:,2]),
                ):
                    use=valid&(denominator>0)
                    for method in ("PDF","median"):
                        aa,bb=numerator,denominator
                        if method=="median":
                            hard=np.digitize(q,MU_LAYER)
                            by_name={"giant_ref_5_10_to_pred_lt2":hard==0,"ref_lt2_to_pred_ge5":hard>=2,
                                     "ref_lt2_to_pred_ge10":hard==3,"ref_lt2_to_pred_5_10":hard==2}
                            if channel in by_name:
                                aa=by_name[channel]
                            else:
                                bb=(hard==2).astype(float)
                        w=weight[use]*bb[use]
                        block_n=np.bincount(ix[use],weights=w*aa[use],minlength=draws.shape[1])
                        block_d=np.bincount(ix[use],weights=w,minlength=draws.shape[1])
                        with np.errstate(divide="ignore",invalid="ignore"):
                            bootstrap=(draws@block_n)/(draws@block_d)
                        lo,hi=interval(bootstrap)
                        value=block_n.sum()/block_d.sum() if block_d.sum()>0 else np.nan
                        line=dict(base=base,candidate=cand,conditioning=context,model=model,reference=ref,
                                  response=channel,definition=method,requested=int((allowed&np.isfinite(r)).sum()),
                                  common_n=int(valid.sum()),nonzero_denominator=int((w>0).sum()),
                                  blocks=int((block_d>0).sum()),weighted_denominator=block_d.sum(),ess=ess(w),
                                  value=value,low95=lo,high95=hi)
                        if model==base:
                            paired[channel,method]=(value,bootstrap)
                        else:
                            v,orig=paired[channel,method]
                            lower,upper=interval(bootstrap-orig)
                            line.update(paired_change=value-v,paired_change_low95=lower,paired_change_high95=upper)
                        result.append(line)
    return result


def evaluate_fields(root,role,models,*,gate_only=False, cache_only=False):
    p,_=receipt_read(root,role)
    offsets=json.loads((root/"roster/roster_receipt.json").read_text())["reference_offsets"]
    refs=chosen_refs(p,offsets)
    marks={}
    if role.startswith("fixed_review"):
        frozen_roles=json.loads((root/"review_freeze.json").read_text())
        assert set(models) <= set(frozen_roles["models"])
    marks={}
    support={}
    k4={}
    if not cache_only:
        working=root/"statistics"/role
        working.mkdir(parents=True,exist_ok=True)
        for name in models:
            with np.load(root/"predictions"/role/f"{name}.npz",allow_pickle=False) as product:
                np.testing.assert_array_equal(product["ls_id"],p["ls_id"])
                support[name] = product["supported"]
        case = "gate_support" if gate_only else "frozen_support"
        cell = np.column_stack((p["chosen"], p["north"], phase_group(p), np.digitize(p["common_observed_r"],[18,20])))
        atom = working/f"{case}.npz"
        if all(name in support for name in STRESS):
            k4["noise_all_support"] = np.logical_and.reduce([support[name] for name in STRESS])
        if not atom.is_file():
            atomic_npz(atom,ls_id=p["ls_id"],cells=cell,**support,
                       optical_triple=support["C"]&support["M"]&support["CM"],
                       optical_four=support["C"]&support["M"]&support["CM"]&support["CME"],
                       wise_triple=p["q12"]&support["W-C"]&support["W-C1"]&support["W-C12"],**k4)
        else:
            frozen=read(atom)
            np.testing.assert_array_equal(frozen["ls_id"],p["ls_id"])
            np.testing.assert_array_equal(frozen["cells"],cell)
            for name,station in support.items():
                np.testing.assert_array_equal(frozen[name],station)
    def apply(name,z,*,store=True,signed=True):
        folder=root/"scores"/role
        path=folder/f"{name}.npz"
        stamp=path.with_suffix(".json")
        if store and stamp.is_file():
            status=json.loads(stamp.read_text())
            saved=read(verified_input(path,stamp,status["sha256"]))
            np.testing.assert_array_equal(saved["ls_id"],p["ls_id"])
            a={k:saved[k] for k in refs}
            px,shells=saved["parallax"],saved["shells"]
        else:
            a,px,shells=evaluate(p,z,refs,signed)
            if store:
                folder.mkdir(parents=True,exist_ok=True)
                atomic_npz(path,ls_id=p["ls_id"],parallax=px,shells=shells,**a)
                save_json(stamp,dict(sha256=sha(path),numeric_rows=len(z["row"])))
        finite_reference=np.isfinite(refs["chosen"]).all(axis=1) & (refs["chosen"][:,1]>0)
        if np.any(~np.isfinite(a["chosen"][z["supported"] & finite_reference,0])):
            raise ValueError(f"Unexpected non-finite chosen-reference score for {role} {name}")
        marks[name]=dict(score=a,parallax=px,shells=shells,supported=z["supported"])
    if not cache_only:
        apply("production_C",old_predictions(role,p))
    audits={}
    for name in models:
        z=z_read(root,role,name,p)
        apply(name,z,signed=name not in STRESS)
        if name=="C" and not (gate_only or cache_only):
            for kind in ("D","H"):
                change,diagnostics=spatial_pdf(z,p,kind)
                apply(kind,change)
                audits[kind]=z["row"],diagnostics
                destination=root/"scores"/role
                atomic_npz(destination/f"prior_{kind}_individual.npz",ls_id=p["ls_id"][z["row"]],
                           row=z["row"],mu=change["mu"],**{k:v for k,v in diagnostics.items() if np.ndim(v)})
    if cache_only:
        return None
    panels=optical_panels(p,marks,base_only=gate_only)
    contrasts,cells,main=field_tables(p,refs,marks,panels,include_cross=not gate_only)
    out=root/"statistics"/role
    out.mkdir(parents=True,exist_ok=True)
    file_prefix="gate_" if gate_only else ""
    csv_rows(out/f"{file_prefix}feature_comparison.csv",[r for r in contrasts if r["selection"].startswith("optical") or r["selection"]=="production_context"])
    csv_rows(out/f"{file_prefix}wise_comparison.csv",[r for r in contrasts if r["selection"].startswith("Q")])
    csv_rows(out/f"{file_prefix}global_cells.csv",cells)
    save_json(out/f"{file_prefix}global_scores.json",main)
    if not gate_only:
        csv_rows(out/"migration.csv",migration(p,refs,marks,panels))
        csv_rows(out/"spatial_prior_sensitivity.csv",[r for r in contrasts if r["selection"]=="spatial"])
        stress=[]
        baseline=next(r for r in main if r["contrast"]=="CM-C" and r["selection"]=="optical_core")
        for row in main:
            if not row["selection"].startswith("stress"):
                continue
            orig=baseline.get("global_gain",np.nan)
            delta=row.get("global_gain",np.nan)-orig
            sensitivity=(np.sign(row.get("global_gain",np.nan))!=np.sign(orig) or
                         abs(delta)>baseline.get("global_bootstrap_se",np.inf))
            k = row["selection"].removeprefix("stress")
            n_c = int(support[f"C-K{k}"].sum())
            n_cm = int(support[f"CM-K{k}"].sum())
            n_all = int(k4["noise_all_support"].sum())
            nominal = int((support["C"]&support["CM"]&support["M"]).sum())
            stress.append(dict(**row,nominal_gain=orig,stress_minus_nominal=delta,sensitive=bool(sensitivity),
                               nominal_common=nominal,stress_C_support=n_c,stress_CM_support=n_cm,all_eight_support=n_all))
        csv_rows(out/"training_noise_sensitivity.csv",stress)
        csv_rows(out/"noise_focal_domains.csv",[r for r in contrasts if r["selection"].startswith("stress") and "|"
                                                not in r["domain"]])
        details=[]
        for scenario,(rows,a) in audits.items():
            for population_id,label in enumerate(P_NAMES):
                group=phase_group(p)[rows]==population_id
                w=p["weight"][rows[group]]
                if not len(w):
                    continue
                def avg(x):
                    return np.average(x[group],weights=w)
                details.append(dict(scenario=scenario,population=label,n=len(w),ess=ess(w),
                            f_eff_lt_0p01=avg(a["effective_fraction"]<.01),
                            f_eff_median=weighted_mid(a["effective_fraction"][group],w),
                            quadrature_l1_max=a["quadrature_l1_max"],quadrature_test_n=a["quadrature_test_n"],
                            **{f"{time}_{side}_gt_0p01":avg(a[key][:,i]>.01)
                               for key,time in (("old_edge_mass","before"),("new_edge_mass","after"))
                               for i,side in enumerate(("grid_left","grid_right","occupied_left","occupied_right"))}))
        csv_rows(out/"spatial_prior_support.csv",details)
    return main,contrasts,p,marks


def cluster_tables(root,role,models):
    p,_=receipt_read(root,role)
    result={}
    n=len(p["ls_id"])
    original=member_inputs()
    matches={x:y for x,y in zip(original["ls_id"],original["phase"])}
    published_phase=np.array([matches.get(x,"unclassified") for x in p["ls_id"]])
    for name in models:
        z=z_read(root,role,name,p)
        q=np.full((n,5),np.nan)
        m=np.full(n,np.nan)
        row=z["row"]
        q[row]=z["mu"]
        mu=p["mu"][row]
        m[row]=histogram_cdf(z["mu_edges"],z["mass"],mu+.5)-histogram_cdf(z["mu_edges"],z["mass"],mu-.5)
        result[name]=(q,m,z["supported"])
    frame=root/"statistics"/role
    frame.mkdir(parents=True,exist_ok=True)
    comparisons=[]
    panels=optical_panels(p,{k:dict(supported=v[2]) for k,v in result.items()} | {"production_C":{"supported":np.zeros(n,bool)}})
    for base,cand,asked,context in panels:
        if base=="production_C":
            continue
        a,am,sa=result[base]
        b,bm,sb=result[cand]
        common=asked&sa&sb if not context.startswith("stress") else asked&np.isfinite(a[:,2]+b[:,2])
        for g in np.unique(p["system"]):
            system=p["system"]==g
            sigma=float(np.unique(p["scale_common_sigma"][system])[0])
            phase_domains=[("all","all",np.ones(n,bool))]
            phase_domains.extend(("closeout_sequence",str(phase),p["phase"]==phase) for phase in np.unique(p["phase"][system]))
            phase_domains.extend(("inherited_phase",str(phase),published_phase==phase)
                                 for phase in np.unique(published_phase[system]) if phase!="unclassified")
            for taxonomy,phase,phase_mask in phase_domains:
                for lo,hi in ((-np.inf,21),(-np.inf,18),(18,20),(20,21)):
                    mask=system&phase_mask&(p["common_observed_r"]>=lo)&(p["common_observed_r"]<hi)
                    i=np.flatnonzero(mask&common)
                    detail=dict(role=role,system=g,phase=phase,taxonomy=taxonomy,r_low=lo,r_high=hi,
                                base=base,candidate=cand,condition=context,requested=int((mask&asked).sum()),common_n=len(i),
                                base_support=int((sa&mask&asked).sum()),candidate_support=int((sb&mask&asked).sum()),
                                shared_ref_sigma_mu=sigma)
                    if len(i):
                        rng=np.random.default_rng(20261129)
                        x,y=a[i,2]-p["mu"][i],b[i,2]-p["mu"][i]
                        shared=rng.normal(0,sigma,384)
                        xx,yy=np.empty(384),np.empty(384)
                        for j in range(384):
                            k=rng.integers(len(i),size=len(i))
                            xx[j]=np.median(x[k])
                            yy[j]=np.median(y[k])
                        xm,ym=np.median(x),np.median(y)
                        detail.update(base_bias_mu=xm,candidate_bias_mu=ym,absolute_bias_improvement=abs(xm)-abs(ym),
                                      reaches_practical_amplitude=bool(abs(xm)-abs(ym)>=.1),base_individual_nmad=1.4826*np.median(abs(x-xm)),
                                      candidate_individual_nmad=1.4826*np.median(abs(y-ym)),
                                      base_halfmag_median=np.median(am[i]),candidate_halfmag_median=np.median(bm[i]),
                                      member_bias_difference_low=interval(yy-xx)[0],member_bias_difference_high=interval(yy-xx)[1],
                                      base_shared_bias_low=interval(xx-shared)[0],base_shared_bias_high=interval(xx-shared)[1],
                                      candidate_shared_bias_low=interval(yy-shared)[0],candidate_shared_bias_high=interval(yy-shared)[1],
                                      shared_abs_improvement_low=interval(abs(xx-shared)-abs(yy-shared))[0],
                                      shared_abs_improvement_high=interval(abs(xx-shared)-abs(yy-shared))[1])
                    comparisons.append(detail)
    csv_rows(frame/"cluster_comparison.csv",comparisons)
    atomic_npz(frame/"cluster_source_curves.npz",ls_id=p["ls_id"],source_id=p["source_id"],TYPE=p["TYPE"],r=p["common_observed_r"],
               system=p["system"],phase=p["phase"],published_phase=published_phase,mu_ref=p["mu"],reference_sigma=p["scale_common_sigma"],
               **{f"{name}_{label}":v for name,(a,b,c) in result.items() for label,v in zip(("mu","halfmag","support"),(a,b,c))})


def decision(root):
    main,_,_,_=evaluate_fields(root,"development_fields",tuple(BASE_MODELS),gate_only=True)
    cov,_=coverage(root,tuple(BASE_MODELS))
    q1=next(r["q1_only_fraction"] for r in cov if r["role"]=="coverage" and r["domain"]==r["hemisphere"]==r["magnitude"]=="all")
    rules={(r["contrast"],r["selection"]):r for r in main}
    def ok(name,domain):
        return rules[name,domain]["passed"]
    q1_exp=ok("W-C1-W-C","Q12") and q1>=.05
    traits=[name for name in ("W-C1","W-C12") if ok(f"{name}-W-C","Q12")]
    combined=ok("CM-C","optical_core") and bool(traits)
    prefer="W-C12" if "W-C12" in traits and ("W-C1" not in traits or ok("W-C12-W-C1","Q12")) else ("W-C1" if "W-C1" in traits else None)
    names=[]
    if q1_exp:
        names.extend(("Q1-C","Q1-C1"))
    if combined:
        names.extend(("Q12-CM","Q12-CM12" if prefer=="W-C12" else "Q12-CM1"))
    out=root/"decision.json"
    record=dict(protocol=sha(CONFIG), development_roles=["development_fields"],q1_only_weighted=q1,
              trigger_q1=q1_exp,trigger_combined=combined,additional_models=names,
              q12_preferred=prefer,decisions=main, fixed_review_candidate_scores_opened=False)
    save_json(out,record)
    print({"additional_models":names,"q1_fraction":q1,"preferred":prefer},flush=True)


def freeze(root):
    gate=root/"decision.json"
    doc=json.loads(gate.read_text())
    names=[*BASE_MODELS,*STRESS,*doc["additional_models"]]
    assert len(names)<=19
    fitted = {name:json.loads((root/"models"/f"{name}.json").read_text()) for name in names}
    for a,b in [("C","M"),("C","CM"),("C","CME"),("W-C","W-C1"),("W-C","W-C12"),
                *((f"C-K{k}",f"CM-K{k}") for k in range(1,5))]:
        for field in ("identity_sha256","target_sha256","measurement_sha256","reference_label_sha256","weight_sha256"):
            assert fitted[a][field] == fitted[b][field], (a,b,field)
    main,_,_,_=evaluate_fields(root,"development_fields",names)
    cluster_tables(root,"development_clusters",names)
    chosen=next((r for r in main if r["contrast"]=="Q1-C1-Q1-C" and r["selection"]=="Q1_only"),{})
    use_q1=doc["trigger_q1"] and chosen.get("passed",False)
    save_json(root/"review_freeze.json",dict(protocol=sha(CONFIG),dev_gate=sha(gate),models=names,additional_models=doc["additional_models"],
              q12_preferred=doc["q12_preferred"],enable_q1_only=bool(use_q1),model_receipts={n:sha(root/"models"/f"{n}.json") for n in names},
              frozen_dev_scores=sha(root/"statistics/development_fields/global_scores.json"),fixed_review_candidate_scores_opened=False))
    print("Fixed review frozen",names,flush=True)


def route(root,role,freeze,p,metric):
    coverage_sample=role=="coverage"
    if coverage_sample:
        p,_=receipt_read(root,role)
        metric={name:dict(supported=z_read(root,role,name,p)["supported"]) for name in freeze["models"] if name not in STRESS}
    good=np.full(len(p["ls_id"]),"C",dtype="U12")
    text=np.full(len(good),"no_eligible_WISE",dtype="U40")
    weak=(p["wise_snr"][:,0]<5)&np.isfinite(p["wise_snr"][:,0])
    text[weak]="W1_low_SNR"
    contaminated=(p["wise_wisemask"][:,0]>0)|(p["wise_fracflux"][:,0]>=1)
    text[contaminated]="W1_contaminated"
    missing=(p["wise_nobs"][:,0]<=0)|~np.isfinite(p["wise_flux"][:,0])
    text[missing]="W1_missing_or_unobserved"
    text[p["q1"]&~p["q12"]]="Q1_only_no_dev_route"
    text[p["q12"]]="Q12_no_dev_route"
    q1_route="Q1-C1"
    if freeze["enable_q1_only"]:
        good[p["q1"]&~p["q12"]&metric[q1_route]["supported"]]=q1_route
        text[p["q1"]&~p["q12"]&~metric[q1_route]["supported"]]="W1_outside_support"
    q12=freeze["q12_preferred"]
    if q12:
        mask=p["q12"]&metric[q12]["supported"]
        good[mask]=q12
        text[p["q12"]&~metric[q12]["supported"]]="WISE_outside_support"
        if q12=="W-C12":
            fallback=p["q12"]&~mask&metric["W-C1"]["supported"]
            if next(r for r in json.loads((root/"decision.json").read_text())["decisions"] if
                    r["contrast"]=="W-C1-W-C" and r["selection"]=="Q12")["passed"]:
                good[fallback]="W-C1"
    status=np.zeros(len(good),bool)
    for model in np.unique(good):
        use=good==model
        status[use]=metric[model]["supported"][use]
    text[(good!="C")&(text!="WISE_outside_support")]="WISE_candidate"
    text[(good=="W-C1")&(text=="WISE_outside_support")]="five_band_outside_support"
    text[~status]="no_supported_model"
    bands=np.where(good=="W-C12",5,np.where(good=="C",3,4))
    bands[~status]=0
    dest=root/"statistics"/role
    dest.mkdir(parents=True,exist_ok=True)
    atomic_npz(dest/"routed_candidate.npz",ls_id=p["ls_id"],TYPE=p["TYPE"],used_bands=bands,model_version=good,
               support_status=status,fallback_reason=text)
    w=p["coverage_weight"] if coverage_sample else p["weight"]
    bands_summary=[]
    for model in np.unique(good):
        a=(good==model)
        for reason in np.unique(text[a]):
            use=a&(text==reason)
            row=dict(model=model,fallback_reason=reason,n=int(use.sum()),weight_fraction=np.sum(w[use])/np.sum(w))
            if not coverage_sample:
                z=metric[model]["score"]["chosen"][:,0]
                c=metric["C"]["score"]["chosen"][:,0]
                ok=use&np.isfinite(z+c)
                row.update(chosen_comparison_n=int(ok.sum()),chosen_gain=np.average((z-c)[ok],weights=w[ok]) if ok.any() else None)
            bands_summary.append(row)
    total_row=dict(model="routed_all",fallback_reason="all_routed_rows",n=len(good),weight_fraction=1.,
                   supported_n=int(status.sum()), supported_weight_fraction=np.sum(w[status])/np.sum(w))
    if not coverage_sample:
        routed_score=np.full(len(good),np.nan)
        for model in np.unique(good):
            use=good==model
            routed_score[use]=metric[model]["score"]["chosen"][use,0]
        c=metric["C"]["score"]["chosen"][:,0]
        ok=np.isfinite(routed_score+c)&status
        total_row.update(chosen_comparison_n=int(ok.sum()),
                         chosen_gain=np.average((routed_score-c)[ok],weights=w[ok]) if ok.any() else None)
    bands_summary.append(total_row)
    csv_rows(dest/"routing_summary.csv",bands_summary)


def reference_overlap(root):
    lines=[]
    for role in ("development_fields","fixed_review_fields"):
        p,_=receipt_read(root,role)
        cross=np.column_stack(tuple(p[k] for k in ("gaia_geometry_quality","specdis_qualified",
                                                    "spdist_qualified","gaia_signed_quality")))
        flags, index=np.unique(cross,axis=0,return_inverse=True)
        for j,(gaia,specdis,spdist,signed) in enumerate(flags):
            keep=index==j
            w=p["weight"][keep].astype("f8")
            lines.append(dict(role=role,gaia_geometry=bool(gaia), specdis=bool(specdis),spdist=bool(spdist),
                              gaia_signed=bool(signed),unique_sources=int(keep.sum()),weight=w.sum(),
                              occupied_blocks=len(np.unique(p["sky_block"][keep])),
                              ref_entries=int(gaia)+int(specdis)+int(spdist)+int(signed),
                              total_reference_entries=(int(gaia)+int(specdis)+int(spdist)+int(signed))*int(keep.sum())))
    csv_rows(root/"statistics/reference_overlap.csv",lines)


def delivery(root):
    doc=json.loads((root/"review_freeze.json").read_text())
    models=doc["models"]
    _,_,p,m=evaluate_fields(root,"fixed_review_fields",models)
    cluster_tables(root,"fixed_review_clusters",models)
    cov,support=coverage(root,models)
    reference_overlap(root)
    csv_rows(root/"statistics/wise_coverage.csv",cov)
    csv_rows(root/"statistics/training_and_support.csv",support)
    route(root,"coverage",doc,None,None)
    route(root,"fixed_review_fields",doc,p,m)
    outputs={str(path.relative_to(root)):sha(path) for path in (root/"statistics").rglob("*")
             if path.is_file() and path.suffix in (".csv",".json")}
    for item in (root/"statistics").rglob("*support.npz"):
        outputs[str(item.relative_to(root))]=sha(item)
    repo=CONFIG.parents[1]
    files=[*sorted((repo/"scripts").glob("photdis_advisor_*")), repo/"src/photdis/baseline_v0.py",
           repo/"src/photdis/unified_qrf.py",repo/"src/photdis/v3/metrics.py"]
    runtime=dict(python=platform.python_version(), platform=platform.platform(),
                 library_versions={name:version(name) for name in ("numpy","scipy","scikit-learn","joblib","astropy","matplotlib","fitsio")},
                 compute_job=os.environ.get("SLURM_JOB_ID"),code={str(p.relative_to(repo)):sha(p) for p in files})
    save_json(root/"runtime.json",runtime)
    save_json(root/"complete.json",dict(protocol=sha(CONFIG),review_freeze=sha(root/"review_freeze.json"),
              runtime=sha(root/"runtime.json"),outputs=outputs))
    print(f"Completed with {len(models)} fits and {len(outputs)} table receipts",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("stage",choices=("decision","freeze","delivery"))
    args=parser.parse_args()
    require_compute()
    {"decision":decision,"freeze":freeze,"delivery":delivery}[args.stage](args.output)
