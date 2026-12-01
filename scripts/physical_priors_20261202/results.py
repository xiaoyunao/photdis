"""Evaluate frozen physical and empirical distributions on common identities."""
import argparse
from audit import calibration_table, describe
import numpy as np
import pandas as pd
from scipy.special import ndtr, logsumexp
from common import *
from frames import ROLES,SURVEY_FIELDS
from physics import NAMES
from templates import COMP
from photdis_closeout_common import quantile,ess,block_draws,interval
from photdis_advisor_statistics import (chosen_refs, field_tables, evaluate, normal_log_score, phase_group, P_NAMES)
from unified_sample_production import histogram_cdf


def physical(role):
    paths=sorted((ROOT/"predictions").glob(role+"_*.npz"))
    protocol=doc(OUT/"protocol.json")
    p=read(verified_input(ROOT/"rosters"/f"{role}.npz",OUT,protocol["rosters"][role]["sha256"]))
    pieces=[]
    for path in paths:
        info=doc(path.with_suffix(".json"))
        assert info["protocol"]==sha(OUT/"protocol.json")
        pieces.append(read(verified_input(path,OUT,info["sha256"])))
    z={k:pieces[0][k] if k=="edges" else np.concatenate([part[k] for part in pieces]) for k in pieces[0]}
    np.testing.assert_array_equal(z["ls_id"],p["ls_id"])
    assert (z["TYPE"]==b"PSF").all() and len(z["ls_id"])==len(np.unique(z["ls_id"]))
    for k in ("mass","branch","prior_branch","shells"):
        np.testing.assert_allclose(z[k].sum(axis=-1),1,atol=1e-8)
    prob=z["branch"];pi=z["prior_branch"];logz=z["log_branch_evidence"]
    use=(prob[:,:,0]>1e-240)&(prob[:,:,1]>1e-240)
    with np.errstate(divide="ignore",invalid="ignore"):
        observed=np.log(prob[:,:,1])-np.log(prob[:,:,0])
        odds=np.log(pi[:,:,1])-np.log(pi[:,:,0])
        bf=(logz[:,:,1]-np.log(pi[:,:,1]))-(logz[:,:,0]-np.log(pi[:,:,0]))
    np.testing.assert_allclose(observed[use],(odds+bf)[use],rtol=1e-9,atol=1e-9)
    return p,z


def wq(a,w):
    return quantile(a,w,[.16,.5,.84])


def ratio(x,w):
    return float(np.average(x,weights=w))


def empirical(role,p,name):
    path=ADVISOR/"scores"/role/(name+".npz")
    a=read(verified_input(path,path.with_suffix(".json"),doc(path.with_suffix(".json"))["sha256"]))
    i=p["original_row"]
    np.testing.assert_array_equal(a["ls_id"][i],p["ls_id"])
    scores={k:a[k][i] for k in ("chosen","gaia","specdis","spdist")}
    return dict(score=scores,parallax=a["parallax"][i],shells=a["shells"][i],supported=np.isfinite(a["shells"][i]).all(1))


def migration(role,p,refs,models,common):
    result=[]
    for ref,labels in refs.items():
        center,err=labels.T
        valid=common & np.isfinite(center+err)&(err>0)
        edges=np.r_[-np.inf,10+5*np.log10([2,5,10]),np.inf]
        for form in ("reference_pdf","reference_center"):
            x=center[valid]; e=err[valid]
            refp=np.diff(ndtr((edges[None,:]-x[:,None])/e[:,None]),axis=1) if form=="reference_pdf" else np.eye(4)[np.digitize(x,edges[1:-1])]
            for model,m in models.items():
                s=m["shells"][valid]
                w=p["weight"][valid]
                for name,v,base in (("giants_5_10_to_lt2",s[:,0],refp[:,2]*(phase_group(p)[valid]==3)),
                               ("lt2_to_ge5",s[:,2:].sum(1),refp[:,0]),*((f"assigned_5_10_from_{origin}",refp[:,j],s[:,2]) for j,origin in enumerate(("lt2","2_5","5_10","ge10")))):
                    b=w*base
                    result.append(dict(role=role,reference=ref,definition=form,model=model,response=name,
                       common_n=len(w),weighted_denominator=b.sum(),weighted_joint=np.dot(b,v),
                       fraction=np.dot(b,v)/b.sum() if b.sum()>0 else None,ess=ess(b)))
    return result


def fields(role,p,z,out):
    refs=chosen_refs(p,doc(ADVISOR/"roster/roster_receipt.json")["reference_offsets"])
    metrics={k:empirical(role,p,k) for k in ("production_C","C","CM","W-C1")}
    metrics["R_prod"]=dict(supported=metrics["production_C"]["supported"]|metrics["W-C1"]["supported"])
    use=p["q12"]&metrics["W-C1"]["supported"]
    for k in ("parallax","shells"):
        metrics["R_prod"][k]=np.where(use[:,None],metrics["W-C1"][k],metrics["production_C"][k])
    metrics["R_prod"]["score"]={k:np.where(use[:,None],metrics["W-C1"]["score"][k],metrics["production_C"]["score"][k]) for k in refs}
    n=len(use)
    ez=np.broadcast_to(z["edges"],(n,len(z["edges"])))
    for j,name in enumerate(NAMES[:4]):
        instance=dict(row=np.arange(n),mu=z["mu"][:,j],mu_edges=ez,mass=z["mass"][:,j])
        a,par,s=evaluate(p,instance,refs,signed=False)
        np.testing.assert_allclose(s,z["shells"][:,j],atol=1e-6)
        metrics[name]=dict(score=a,parallax=par,shells=s,supported=np.ones(n,bool))
    common=np.logical_and.reduce([metrics[m]["supported"] for m in ("production_C","C","CM","G","H")])
    pairs=[("production_C","G"),("CM","G"),("C","G"),("production_C","H"),("CM","H"),("C","H"),("G","H"),
           ("G","G_local_density"),("G","G_wide_population"),("R_prod","G")]
    panels=[(a,b,common,"shared_physical") for a,b in pairs]
    for base in ("production_C","CM","W-C1"):
        requested=p["q12"] if base=="W-C1" else np.ones(n,bool)
        panels.append((base,"G",requested,"Q12" if base=="W-C1" else "direct_"+base))
    detail,cells,decisions=field_tables(p,refs,metrics,panels,include_cross=False)
    out["field_statistics"] += [dict(role=role,**r) for r in detail if r["reference"]!="gaia_signed"]
    out["global_cells"] += [dict(role=role,**r) for r in cells]
    out["field_decision"] += [dict(role=role,common_support=int(common.sum()),selected=n,**r) for r in decisions]
    out["migration"]+=migration(role,p,refs,{k:metrics[k] for k in ("C","CM","G","H","production_C")},common)


def clusters(role,p,z,out):
    r=p["common_observed_r"]; n=len(r)
    full={}; common=np.ones(n,bool)
    for name in ("C","CM"):
        path=ADVISOR/"predictions"/role/(name+".npz")
        old=read(verified_input(path,path,doc(path.with_suffix(".json"))["sha256"]))
        i=p["original_row"]
        np.testing.assert_array_equal(old["ls_id"][i],p["ls_id"])
        good=old["supported"][i]
        j=np.searchsorted(old["row"],i[good])
        np.testing.assert_array_equal(old["row"][j],i[good])
        full[name]=(good,old["mu"][j,2],old["mass"][j],old["mu_edges"][j])
        common&=good
    for k,m in enumerate(NAMES):
        full[m]=(np.ones(n,bool),z["mu"][:,k,2],z["mass"][:,k],np.broadcast_to(z["edges"],(n,len(z["edges"]))))
    summary={}
    for name,(ok,mid,mass,e) in full.items():
        c=p["mu"][ok]; sig=p["scale_common_sigma"][ok]
        vals=np.full((n,3),np.nan)
        vals[ok]=np.column_stack((mid-c,histogram_cdf(e,mass,c+.5)-histogram_cdf(e,mass,c-.5),normal_log_score(e,mass,c,sig)))
        summary[name]=vals
    for system in np.unique(p["system"]):
        for lo,hi in ((-np.inf,21),(-np.inf,16),(16,18),(18,20),(20,21)):
            sub=(p["system"]==system)&(r>=lo)&(r<hi)
            use=np.where(sub&common)[0]
            if not len(use): continue
            w=p["weight"][use]; truth=p["mu"][use]
            rng=np.random.default_rng(20261202)
            strata=np.digitize(r[use],[16,18,20,20.5])
            draws=np.concatenate([rng.choice(idx,(384,len(idx))) for level in np.unique(strata)
                                  for idx in [np.where(strata==level)[0]]],axis=1)
            scale=rng.normal(0,p["scale_common_sigma"][use][0],384)
            x=summary["CM"][use,0]; orig=wq(x,w)[1]
            for name,vals in summary.items():
                d,half,ll=vals[use].T; med=wq(d,w)[1]
                boot=[]; scale_only=[]
                for ix,shift in zip(draws,scale):
                    cx=wq(x[ix],w[ix])[1]; cy=wq(d[ix],w[ix])[1]
                    boot.append((abs(cx)-abs(cy),abs(cx-shift)-abs(cy-shift)))
                    scale_only.append(abs(orig-shift)-abs(med-shift))
                bounds=np.quantile(boot,[.025,.975],axis=0)
                gain=abs(orig)-abs(med)
                halfim=wq(half,w)[1]-wq(summary["CM"][use,1],w)[1]
                scoreim=ratio(ll-summary["CM"][use,2],w)
                out["cluster_comparison"].append(dict(system=system,role=role,r_low=lo,r_high=hi,model=name,requested=int(sub.sum()),
                    common_n=len(w),estimated_members=w.sum(),ess=ess(w),median_bias=med,halfmag_median=wq(half,w)[1],
                    average_log_score=ratio(ll,w),improvement_over_CM=gain,halfmag_change=halfim,score_change=scoreim,
                    member_low=bounds[0,0],member_high=bounds[1,0],shared_scale_low=np.quantile(scale_only,.025),
                    shared_scale_high=np.quantile(scale_only,.975),joint_low=bounds[0,1],joint_high=bounds[1,1]))
    records=[]
    for name,v in summary.items():
        if name not in ("C","CM","G","K"):continue
        records.append(pd.DataFrame(dict(role=role,model=name,ls_id=p["ls_id"][common],system=p["system"][common],
                     r=r[common],weight=p["weight"][common],residual=v[common,0],half=v[common,1])))
    return pd.concat(records)


def sensitivity(role,p,z,out):
    r=p["common_observed_r"]; c=p["common_mag0"][:,0]-p["common_mag0"][:,1]
    d=z["mu"][:,1,2]-z["mu"][:,0,2]
    far=z["shells"][:,1,2:].sum(1)-z["shells"][:,0,2:].sum(1)
    flag=(abs(d)>=.5)|(abs(far)>=.20); weight=p["weight"]
    for lo,hi in ((20,21),(21,22),(22,23),(21,23)):
        for cat,mask in [("all",np.ones(len(r),bool)),("north",p["north"]),("south",~p["north"]),
                         *((f"gr_{i}",bin_id(c,GR)==i) for i in range(len(GR)-1))]:
            keep=mask&(r>=lo)&(r<hi); w=weight[keep]
            if not len(w): continue
            dq=wq(d[keep],w); fq=wq(far[keep],w)
            row=dict(role=role,r_low=lo,r_high=hi,domain=cat,n=len(w),ess=ess(w),weight=w.sum(),
                     delta_mu16=dq[0],delta_mu50=dq[1],delta_mu84=dq[2],delta_far16=fq[0],delta_far50=fq[1],delta_far84=fq[2],
                     sensitive=ratio(flag[keep],w),misfit_fraction=ratio(z["misfit"][keep],w),
                     region_blocks=len(np.unique(p["sky_block"][keep])))
            for k,name in enumerate(("G","H")):
                row[name+"_width68"]=wq(z["mu"][keep,k,3]-z["mu"][keep,k,1],w)[1]
                row[name+"_giant"]=ratio(z["branch"][keep,k,1],w)
            out["faint_sensitivity"].append(row)
    if role not in SURVEY_FIELDS:return
    records=[]
    for k,model in enumerate(("G","H")):
        for b,band in enumerate(("i","y")):
            v=z["held_predictive"][:,k,b]; ok=np.isfinite(v[:,0])
            normalized=v[:,1]/p["held_err"][:,b]
            records.append(pd.DataFrame(dict(field=role,model=model,band=band,ls_id=p["ls_id"],r=r,gr=c,delta_mu=d,
                                             weight=weight,valid=ok,normalized_residual=normalized)))
            for lo in (20,21,22):
                for label,domain in [("compact",np.ones(len(r),bool)),("old_hsc_star",p["old_hsc_star"].astype(bool)),
                                     *((f"gr_{i}",bin_id(c,GR)==i) for i in range(len(GR)-1))]:
                    take=domain & ok & (r>=lo)&(r<lo+1); w=weight[take]
                    if not len(w): continue
                    a=v[take]; q=wq(normalized[take],w)
                    out["heldout_bands"].append(dict(field=role,model=model,band=band,domain=label,r_low=lo,r_high=lo+1,
                       selected=int((domain&(r>=lo)&(r<lo+1)).sum()),valid=len(w),weight=w.sum(),ess=ess(w),
                       negative_flux=int((p["held_flux"][take,b]<=0).sum()),log_score=ratio(a[:,0],w),
                       residual_nMgy=wq(a[:,1],w)[1],resid_over_measurement_sigma16=q[0],resid_over_measurement_sigma50=q[1],
                       resid_over_measurement_sigma84=q[2],center68=ratio((a[:,2]>=.16)&(a[:,2]<=.84),w),
                       center95=ratio((a[:,2]>=.025)&(a[:,2]<=.975),w),giant_prior_to_held=ratio(z["branch"][take,k,1],w),
                       giant_after_held=ratio(z["held_branch"][take,k,b,1],w)))
    return pd.concat(records)


def local_lf():
    a=read(ROOT/"templates/population.npz")
    m=a["mag"]+np.asarray(doc(OUT/"protocol.json")["calibration"]["offset"])
    gr=bin_id(m[:,0]-m[:,1],GR); rz=bin_id(m[:,1]-m[:,2],RZ); mg=bin_id(m[:,0],MG)
    vals=[]; tags=a["tags"]
    for j,comp in enumerate(COMP):
        w=a["weights"][:,j].astype(float)
        df=pd.DataFrame(dict(gr=gr,rz=rz,Mg=mg,phase=tags[:,4].astype(int),gravity=tags[:,5].astype(int),
                              binary=tags[:,6].astype(int),weight=w))
        tab=df.groupby(["gr","rz","Mg","phase","gravity","binary"]).weight.sum().reset_index()
        tab["conditional"]=tab.weight/tab.groupby(["gr","rz"]).weight.transform("sum"); tab["component"]=comp
        vals.append(tab)
    pd.concat(vals).to_csv(OUT/"local_conditional_lf.csv.gz",index=False)
    physical=[]
    for j,comp in enumerate(COMP):
        for q,field in enumerate(("FeH","alpha","age","initial_mass","phase","gravity","binary")):
            v=tags[:,q] if q!=3 else np.digitize(tags[:,3],[.1,.2,.5,.8,1.,1.5,2.,5.,10.])
            tab=pd.DataFrame(dict(value=v,weight=a["weights"][:,j])).groupby("value").weight.sum().reset_index()
            tab["quantity"]=field;tab["component"]=comp;physical.append(tab)
    pd.concat(physical).to_csv(OUT/"population_weights.csv",index=False)


def run(role_list):
    start()
    work=ROOT/"evaluations"
    work.mkdir(exist_ok=True)
    if "lf" in role_list:
        calibration_table()
        local_lf()
    if "combine" in role_list:
        return combine(work)

    out={k:[] for k in ("field_statistics","global_cells","field_decision","migration","cluster_comparison","faint_sensitivity","heldout_bands","observed_lf","physical_terms")}
    for role in role_list:
        if role=="lf":continue
        out={k:[] for k in out}
        print("Verifying",role,flush=True)
        p,z=physical(role)
        record,examples=describe(p,z,role)
        save_json(work/f"{role}_sources.json",record)
        pd.DataFrame(examples).to_csv(work/f"{role}_odds.csv.gz",index=False)
        if "fields" in role:fields(role,p,z,out)
        elif "clusters" in role:clusters(role,p,z,out).to_csv(work/f"{role}_cluster_plot.csv.gz",index=False)
        else:
            v=sensitivity(role,p,z,out)
            if v is not None:v.to_csv(work/f"{role}_deep_plot.csv.gz",index=False)
        for k,name in enumerate(NAMES[:z["mass"].shape[1]]):
            for s,mask in [("all",np.ones(len(p["ls_id"]),bool)),
                           *((n,phase_group(p)==i) for i,n in enumerate(P_NAMES) if "class_label" in p)]:
                if not mask.any():continue
                w=p["weight"][mask]
                out["physical_terms"].append(dict(role=role,model=name,group=s,n=len(w),prior_giant=ratio(z["prior_branch"][mask,k,1],w),
                           posterior_giant=ratio(z["branch"][mask,k,1],w),delta_mu_to_G=wq(z["mu"][mask,k,2]-z["mu"][mask,0,2],w)[1],
                           delta_giant_to_G=ratio(z["branch"][mask,k,1]-z["branch"][mask,0,1],w),bad_fit=ratio(z["misfit"][mask],w),
                           boundary_mean=ratio(z["boundary"][mask,k,:].sum(1),w)))
        if role=="faint":
            g,r,y=p["common_mag0"].T
            for gr,rz in BOXES:
                ids=np.flatnonzero((bin_id(g-r,GR)==gr)&(bin_id(r-y,RZ)==rz))
                for j,name in enumerate(("G","H")):
                    hist=np.zeros(len(MG)-1)
                    for i in ids:
                        apparent=g[i]-(z["edges"][:-1]+z["edges"][1:])/2
                        hist+=np.bincount(bin_id(apparent,MG),z["mass"][i,j]*p["weight"][i],minlength=len(hist))
                    for b,x in enumerate(hist):
                        out["observed_lf"].append(dict(gr=gr,rz=rz,model=name,Mg=b,n=len(ids),conditional=x/hist.sum() if len(ids) else None))
        for k,v in out.items():
            if not len(v):continue
            if k=="field_decision":save_json(work/f"{role}_{k}.json",v)
            else:pd.DataFrame(v).to_csv(work/f"{role}_{k}.csv.gz",index=False)


def combine(work):
    save_json(OUT/"source_products.json",[doc(work/f"{role}_sources.json") for role in ROLES])
    for k in ("odds","cluster_plot","deep_plot","field_statistics","global_cells","migration","cluster_comparison","faint_sensitivity","heldout_bands","observed_lf","physical_terms"):
        paths=sorted(work.glob(f"*_{k}.csv.gz"))
        pd.concat([pd.read_csv(path) for path in paths]).to_csv(OUT/(k+".csv.gz"),index=False)
    decisions=sum((doc(work/f"{role}_field_decision.json") for role in ROLES[:2]),[])
    stats=pd.read_csv(OUT/"field_statistics.csv.gz")
    chosen=stats[(stats.reference=="chosen")&(stats.domain=="all")]
    for row in decisions:
        # The five-model intersection is a roster property. Direct comparison denominators differ.
        row["five_model_common_pdf"]=row.pop("common_support")
        table=chosen[(chosen.role==row["role"])&(chosen.selection==row["selection"])]
        pair=table[(table.candidate+"-"+table.base)==row["contrast"]].iloc[0]
        row["chosen_reference_requested"]=int(pair.requested)
        row["chosen_reference_common"]=int(pair.common_n)
    save_json(OUT/"field_decision.json",decisions)
    df=pd.read_csv(OUT/"cluster_comparison.csv.gz"); t=df[(df.model=="K")&(df.r_low==20)&(df.role=="fixed_review_clusters")]
    reaches=(t.improvement_over_CM>=.1)&((t.halfmag_change>0)|(t.score_change>0))
    save_json(OUT/"decision.json",dict(G=[x for x in decisions if x["contrast"] in ("G-production_C","G-CM")],
              K_pass=bool(len(t)==4 and reaches.sum()>=3 and (t.improvement_over_CM>=-.05).all()),K_reaching=t.system[reaches].tolist(),
              tables={f.name:sha(f) for f in sorted(OUT.iterdir()) if f.is_file() and f.name!="decision.json"}))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("roles",nargs="+",choices=(*ROLES,"lf","combine"))
    run(parser.parse_args().roles)
