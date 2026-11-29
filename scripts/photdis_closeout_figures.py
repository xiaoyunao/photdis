"""Render the seven paper plates and two appendices from frozen compact evidence."""

import argparse
import csv
import json
from pathlib import Path

import healpy as hp
import matplotlib as mpl
import numpy as np
from matplotlib.colors import LogNorm, Normalize, TwoSlopeNorm
from matplotlib.ticker import FuncFormatter, NullFormatter

from photdis_figure_style import BLUE, GREEN, GRAY, ORANGE, STYLE
from unified_sample_population import GROUPS
from v3_8_direct_figures import plt
from v3_10_figures import check_templates
from photdis_closeout_common import CFG, FROZEN, RESULT, atomic_npz, csv_rows, ess, finish, quantile, read, sha, verified_input

DEST=RESULT/"figures"
DEST_SCRIPT=Path(__file__)
PAGE_WIDTH=CFG["figures"]["width_mm"]/25.4
PAPER={**STYLE,"font.size":8.5,"axes.labelsize":8.5,"axes.titlesize":9,"xtick.labelsize":7.5,
       "ytick.labelsize":7.5,"legend.fontsize":7,"axes.linewidth":.65,"pdf.fonttype":42}
QRF="#222222"
SIMPLE="#168896"
BJ="#a07512"
DIFF="RdBu_r"
CLASS_NAMES=("Ordinary dwarfs","Metal-poor dwarfs","Unknown-metallicity dwarfs","Giants","Intermediate gravity","Unclassified")
REF_NAMES={"gaia":"Gaia geometry","specdis":"SpecDis","spdist":"SPDist"}
SCENARIO={"empirical":("Empirical",QRF),"disk_rich":("Disk-rich",BLUE),"halo_rich":("Halo-rich",ORANGE)}
DIST_EDGES=np.array([0,.5,1.,2.,5.,10.,20.,50.,np.inf])
DIST_LABEL=("<0.5","0.5–1","1–2","2–5","5–10","10–20","20–50","50+")


def table(stage,name):
    with (RESULT/stage/name).open() as stream:
        return list(csv.DictReader(stream))


def array(stage,name):
    p=RESULT/stage/name
    rec=p.with_name("complete.json")
    return read(verified_input(p,rec,json.loads(rec.read_text())["outputs"][name]))


def figures(rows, cols, height, **kwargs):
    fig, ax = plt.subplots(rows,cols,figsize=(PAGE_WIDTH,height/25.4),layout="constrained",squeeze=False,**kwargs)
    fig.get_layout_engine().set(w_pad=.045,h_pad=.035,hspace=.045,wspace=.055)
    return fig,ax


def panel(ax,text):
    ax.text(.035,.96,text,transform=ax.transAxes,va="top",ha="left",fontsize=8.5,
            bbox=dict(facecolor="white",alpha=.91,edgecolor="none",pad=2.),zorder=5)


def save(fig,name,arr,rows=None):
    for i,ax in enumerate([a for a in fig.axes if not a.get_label().startswith("<colorbar")]):
        if not any(t.get_text().startswith(f"({chr(97+i)})") for t in ax.texts):
            panel(ax,f"({chr(97+i)})")
    fig.savefig(DEST/f"{name}.pdf",dpi=300)
    fig.savefig(DEST/f"{name}.png",dpi=300)
    plt.close(fig)
    atomic_npz(DEST/f"{name}.npz",**arr)
    if rows:
        csv_rows(DEST/f"{name}.csv",rows)


def image(fig, ax,x,y,z,label=None,*,cmap="viridis",norm=None):
    masked=np.ma.masked_invalid(z.T)
    quad=ax.pcolormesh(x,y,masked,norm=norm,cmap=cmap,rasterized=True,shading="flat")
    ax.set(xlim=(x[0],x[-1]),ylim=(y[0],y[-1]))
    if label is not None:
        cb=fig.colorbar(quad,ax=ax,label=label,pad=.022,fraction=.053)
        cb.ax.tick_params(length=2)
    return quad


def lognorm(x):
    used=x[np.isfinite(x)&(x>0)]
    if len(used):
        low=max(float(np.quantile(used,.05)),1.)
        return LogNorm(low,max(low*1.1,float(np.quantile(used,.995))))
    return LogNorm(1.,10.)


def hist(x,y,xb,yb,weight=None):
    return np.histogram2d(x,y,bins=(xb,yb),weights=weight)[0]


def log_display(x):
    return np.where(x>0,x,np.nan)


def trend(x,y,edges,weight=None,min_n=12):
    if weight is None:
        weight=np.ones(len(x))
    out=[]
    for lo,hi in zip(edges[:-1],edges[1:]):
        j=(x>=lo)&(x<hi)&np.isfinite(y)&np.isfinite(weight)
        if j.sum()>=min_n:
            qq=quantile(y[j],weight[j],[.16,.5,.84])
            out.append([np.median(x[j]),*qq,j.sum(),ess(weight[j])])
    return np.asarray(out).reshape(-1,6)


def information():
    t=array("coverage","information_domain.npz")
    fig,a=figures(2,2,139)
    r,c=t["r_edges"],t["colour_edges"]
    den=t["S_weight"]
    fraction=np.divide(t["support_weight"],den,out=np.full_like(den,np.nan),where=t["S_n"]>=12)
    vals=(("PSF point-source density",den,"Estimated point sources"),
          ("With a distance PDF",fraction,"Fraction of point sources"),
          ("Independent distance references",t["ref_weight"],"Estimated reference-frame sources"))
    for i,(title,z,label) in enumerate(vals):
        ax=a.ravel()[i]
        image(fig,ax,r,c,z if i==1 else log_display(z),label,norm=Normalize(0,1) if i==1 else lognorm(z))
        for split in (20,21,22):
            ax.axvline(split,color="white",lw=.7,alpha=.8,ls="--")
        n=int(t["measured_sample_n"] if i<2 else t["roster_reference_n"])
        ax.set(xlabel="Observed r (mag)",ylabel="Dereddened g − r (mag)")
        ax.set_title(f"{title}  ·  N={n:,}",loc="right",fontsize=8)
    ax=a[1,1]
    z=t["train_weight"]
    image(fig,ax,c,t["abs_edges"],log_display(z),"Training reference weight",norm=lognorm(z))
    ax.invert_yaxis()
    ax.set(xlabel="Dereddened g − r (mag)",ylabel="Reference absolute g (mag)")
    ax.set_title(f"Common training colour–magnitude diagram  ·  N={int(t['train_n']):,}",loc="right",fontsize=7.3)
    tail=table("seam","gaia_low_luminosity_audit.csv")
    sel=[row for row in tail if row["arm"]=="47_common"]
    tx,ty=([float(row[key]) for row in sel] for key in ("gr","LS_Mg_dered"))
    ax.scatter(tx,ty,s=9,facecolors="none",edgecolors="black",linewidth=.45,label="Low-luminosity Gaia tail")
    ax.legend(loc="lower right",framealpha=.95)
    save(fig,"Fig01_information_domain",dict(**t,pdf_fraction=fraction,low_luminosity_colour=tx,low_luminosity_Mg=ty))


def comparison():
    z=array("references","matched_figure_inputs.npz")
    offsets=json.loads((FROZEN/"training/scales.json").read_text())["offset_mu"]
    fig,a=figures(2,3,120,sharex="col")
    x=np.linspace(-2,2,78)
    rr=np.linspace(-5.0,5.,75)
    rows=[]
    binding={}
    qual={"gaia":"gaia_geometry_quality","specdis":"specdis_qualified","spdist":"spdist_qualified"}
    w=1/z["probability"]
    histograms = {}
    for ref in REF_NAMES:
        mu=z[f"{ref}_mu"]+offsets[ref]
        good=z[qual[ref]]&np.isfinite(mu)&np.isfinite(z["qrf"][:,2])
        u=(mu-10)/5
        v=(z["qrf"][:,2]-10)/5
        delta=z["qrf"][:,2]-mu
        histograms[ref]=(hist(u[good],v[good],x,x,w[good]),hist(u[good],delta[good],x,rr,w[good]))
    shared = [lognorm(np.stack([pair[k] for pair in histograms.values()])) for k in (0,1)]
    for j,ref in enumerate(REF_NAMES):
        mu=z[f"{ref}_mu"]+offsets[ref]
        allowed=z[qual[ref]]&np.isfinite(mu)
        valid=allowed&np.isfinite(z["qrf"][:,2])
        common=valid&np.isfinite(z["simple"][:,2])&np.isfinite(z["bj"][:,2])
        u=(mu-10)/5
        v=(z["qrf"][:,2]-10)/5
        d=z["qrf"][:,2]-mu
        density,residue=histograms[ref]
        for k,y in enumerate((x,rr)):
            image(fig,a[k,j],x,y,log_display(histograms[ref][k]),"Reference weight" if j==2 else None,norm=shared[k])
        a[0,j].plot([x[0],x[-1]],[x[0],x[-1]],color=ORANGE,lw=.8,ls="--")
        a[1,j].axhline(0,color=ORANGE,lw=.8,ls="--")
        a[0,j].set_title(f"{REF_NAMES[ref]}  ·  N={valid.sum():,}",loc="right",fontsize=8)
        a[1,j].set_xlabel("log₁₀ reference distance (kpc)")
        a[1,j].text(.96,.05,f"Common N={common.sum():,}",ha="right",transform=a[1,j].transAxes,fontsize=7,
                     bbox=dict(facecolor="white",edgecolor="none",alpha=.90))
        for name,label,color in (("qrf","QRF",QRF),("simple","Colour grid",SIMPLE),("bj","BJ photo-geo.",BJ)):
            A=trend(u[common],(z[name][:,2]-mu)[common],np.linspace(-2,2,17),w[common],24)
            if len(A):
                a[1,j].plot(A[:,0],A[:,2],marker="o",ms=2,lw=.9,color=color,label=label)
            binding[f"{ref}_{name}_trend"]=A
        if j==0:
            a[0,j].set_ylabel("log₁₀ Photdis distance (kpc)")
            a[1,j].set_ylabel("Distance-modulus residual (mag)")
        rows.append(dict(reference=ref,n_eligible=int(allowed.sum()),n_pdf=int(valid.sum()),n_common=int(common.sum()),
           effective_common=ess(w[common]),qrf_distance_plot_outside=int((valid&((u<x[0])|(u>x[-1])|(v<x[0])|(v>x[-1]))).sum()),
           residual_below=int((valid&(d<rr[0])).sum()),residual_above=int((valid&(d>rr[-1])).sum())))
        binding[f"{ref}_weight_distance"]=density
        binding[f"{ref}_weight_residual"]=residue
    a[1,0].legend(loc="upper right")
    save(fig,"Fig02_same_star_distances",dict(**binding,log_distance_edges=x,residual_edges=rr),rows)


def conditional():
    rows=table("references","weighted_distances.csv")
    pit=table("references","pit_histograms.csv")
    sel=[v for v in rows if all(v[k]==a for k,a in (("reference","specdis"),("region","all"),("coordinate","magnitude_colour"),
              ("reference_scale","common"),("cohort","own"),("method","qrf"),("design","reference_ipw")))]
    x=np.array([13,16,18,20,21,22,23])
    y=np.array([-.5,0,.35,.5,.65,.8,1.,1.2,1.4,1.7,2,2.75])
    n=np.zeros((len(x)-1,len(y)-1))
    effective=n.copy()
    keys=("bias_mu","relative_nmad","severe_fraction","center68","width68")
    data={key:np.full_like(n,np.nan) for key in keys}
    for item in sel:
        r,c=item["cell"].split("/")
        l,u=map(float,r.split(":"))
        b,d=map(float,c.split(":"))
        i=int(np.searchsorted(x,u)-1)
        j=int(np.searchsorted(y,min(d,y[-1]))-1)
        n[i,j]=int(item["n"])
        effective[i,j]=float(item["ess"])
        if n[i,j]>=20 and effective[i,j]>=10:
            for key in keys:
                data[key][i,j]=float(item[key])
    fig,a=figures(2,3,130,sharey=False)
    labels=("Median Δμ (mag)","Relative-distance NMAD","Fraction |Δμ| > 1 mag","Reference-centre inclusion","Median 68% interval (mag)")
    norms=(TwoSlopeNorm(0.,-1.,1.),Normalize(0,.75),Normalize(0,.6),Normalize(0,1),Normalize(0,4))
    for i,(key,title,norm) in enumerate(zip(keys,labels,norms)):
        ax=a.ravel()[i]
        image(fig,ax,x,y,data[key],title,cmap=DIFF if i==0 else "viridis",norm=norm)
        empty=np.ma.masked_where((n==0)|(np.isfinite(data[key])),np.ones_like(n))
        ax.pcolormesh(x,y,empty.T,cmap=mpl.colors.ListedColormap(["#e1e1e1"]),rasterized=True)
        ax.set_xticks([14,17,19,21,23])
        ax.set_xlabel("Observed r (mag)")
        if i in (0,3):
            ax.set_ylabel("Dereddened g − r (mag)")
        ax.set_title(f"SpecDis  ·  N={int(n.sum()):,}",loc="right",fontsize=8)
    ax=a[1,2]
    for lo,color in ((20,BLUE),(21,GREEN),(22,ORANGE)):
        tab=[v for v in pit if v["metric"]=="signed_parallax_predictive_PIT" and v["design"]=="reference_ipw" and float(v["r_lo"])==lo]
        if tab:
            w=np.array([float(v["weight"]) for v in tab])
            ax.stairs(w/w.sum()*10,np.linspace(0,1,11),lw=.9,color=color,label=f"{lo}–{lo+1}, N={int(tab[0]['n']):,}")
    ax.axhline(1,color=GRAY,lw=.65,ls="--")
    ax.set(xlabel="Signed-parallax predictive PIT",ylabel="Probability density")
    ax.legend(loc="lower right",framealpha=.96)
    save(fig,"Fig03_conditional_errors",dict(**data,actual_n=n,effective_n=effective,r_edges=x,colour_edges=y),
         [v for v in rows if v["coordinate"]=="magnitude_population" and v["design"]=="reference_ipw"
          and v["method"]=="qrf" and v["reference_scale"]=="common" and v["cohort"]=="own" and v["region"]=="all"])


def sequence():
    t=array("systems","cluster_figure_inputs.npz")
    fig,a=figures(2,3,123)
    norm=TwoSlopeNorm(0.,-1.5,1.5)
    data={}
    names=("NGC_6362","M13","M92")
    cohorts={name:(t["system"]==name)&~t["in_common_training"]&np.isfinite(t["qrf"][:,2]) for name in names}
    x,y=np.linspace(14,23,60),np.linspace(-4.5,4.5,56)
    density={name:hist(t["common_observed_r"][use],t["qrf"][use,2]-t["mu"][use],x,y)
             for name,use in cohorts.items()}
    count_scale=lognorm(np.stack(list(density.values())))
    for j,name in enumerate(names):
        use=cohorts[name]
        q=t["qrf"][use,2]-t["mu"][use]
        colour=t["common_mag0"][use,0]-t["common_mag0"][use,1]
        mr=t["common_mag0"][use,1]-t["mu"][use]
        r=t["common_observed_r"][use]
        s=a[0,j].scatter(colour,mr,c=q,cmap=DIFF,norm=norm,s=3,lw=0,rasterized=True,alpha=.78)
        cx, cy = np.linspace(-.2,1.35,42), np.linspace(1,10,52)
        faint = hist(colour[r>=20],mr[r>=20],cx,cy)
        iso = max(2.5,.08*np.max(faint))
        if np.max(faint)>iso:
            a[0,j].contour((cx[:-1]+cx[1:])/2,(cy[:-1]+cy[1:])/2,faint.T,levels=[iso],
                          colors=["#222222"],linewidths=.65)
        a[0,j].set(xlim=(-.20,1.35),ylim=(10,1),xlabel="Dereddened g − r (mag)")
        a[0,j].set_title(f"{name.replace('_',' ')}  ·  N={len(q):,}",loc="right",fontsize=8)
        if len(q)>=800:
            h0=image(fig,a[1,j],x,y,log_display(density[name]),norm=count_scale)
        else:
            a[1,j].scatter(r,q,s=4,color=BLUE,alpha=.50,rasterized=True)
            a[1,j].set(xlim=(14,23),ylim=(-4.5,4.5))
        profile=trend(r,q,np.arange(14,23.5,.5),min_n=7)
        if len(profile):
            a[1,j].fill_between(profile[:,0],profile[:,1],profile[:,3],color=ORANGE,alpha=.20,linewidth=0)
            a[1,j].plot(profile[:,0],profile[:,2],lw=1.15,color=ORANGE)
        sigma=float(np.median(t["scale_common_sigma"][use])) if use.any() else 0
        a[1,j].axhspan(-sigma,sigma,color=GRAY,alpha=.38,lw=0)
        a[1,j].axvline(20,color=GRAY,ls=":",lw=.8)
        a[1,j].set_xlabel("Observed r (mag)")
        data[name+"_profile"]=profile
        data[name+"_CMD"]=np.column_stack((colour,mr,q,r))
    a[0,0].set_ylabel("Reference absolute r (mag)")
    a[1,0].set_ylabel("Distance-modulus residual (mag)")
    fig.colorbar(s,ax=a[0,:],label="Δμ (mag)",fraction=.036,pad=.025)
    fig.colorbar(h0,ax=a[1,:],label="Members per cell",fraction=.036,pad=.025)
    save(fig,"Fig04_cluster_sequences",dict(**data,**{f"{k}_counts":v for k,v in density.items()},
               observed_r_edges=x,residual_edges=y),table("systems","cluster_sequence_statistics.csv"))


def population():
    t=array("population","migration_conditionals.npz")
    fig,a=figures(2,3,125)
    norm=Normalize(0,1)
    matrix=t["specdis_empirical_forward"][3]
    raw=t["specdis_empirical"]
    col_labels=[*DIST_LABEL,"No PDF"]
    weight=table("population","weights_and_clipping.csv")
    sample={r["population"]:int(r["n"]) for r in weight if r["reference"]=="specdis" and r["scenario"]=="empirical"}
    layer_support=table("population","reference_layer_support.csv")
    for i,k in enumerate((0,1,4,3)):
        ax=a.ravel()[i]
        plot=ax.imshow(matrix[k].T,extent=(-.5,7.5,-.5,8.5),interpolation="nearest",origin="lower",cmap="viridis",norm=norm)
        ax.set_xticks(np.arange(8),DIST_LABEL,rotation=35,ha="right")
        ax.set_yticks(np.arange(9),col_labels)
        ax.set(xlabel="Reference layer (kpc)",ylabel="Assigned layer (kpc)" if i in (0,3) else None)
        ax.set_title(f"{CLASS_NAMES[k]}  ·  N={sample[GROUPS[k]]:,}",loc="right",fontsize=7.2)
        low=[j for j,s in enumerate(row for row in layer_support if row["reference"]=="specdis"
                    and row["scenario"]=="empirical" and row["population"]==GROUPS[k]
                    and row["reference_assignment"]=="Gaussian integrated") if float(s["ess"])<10]
        for j in low:
            ax.axvspan(j-.5,j+.5,fill=False,hatch="///",lw=0,edgecolor="#888888",alpha=.7)
    fig.colorbar(plot,ax=[a.ravel()[i] for i in range(4)],label="Probability within reference layer",fraction=.03,pad=.021)
    mass=table("population","weighted_luminosity.csv")
    out={}
    ax=a.ravel()[4]
    for name,(label,color) in SCENARIO.items():
        rows=[r for r in mass if r["reference"]=="specdis" and r["population"]=="giant" and r["scenario"]==name]
        edges=np.array([float(r["mr_low"]) for r in rows]+[float(rows[-1]["mr_high"])])
        y=np.array([float(r["fraction"]) for r in rows])
        ax.stairs(y,edges,color=color,label=label,lw=1)
        out[name+"_giant_Mr_fraction"]=y
    ax.set(xlabel="Giants’ reference absolute r (mag)",ylabel="Fraction per 0.5 mag",xlim=(-3.5,7))
    ax.legend(loc="upper right")
    ax=a.ravel()[5]
    response=table("population","responses.csv")
    for j,(name,(label,color)) in enumerate(SCENARIO.items()):
        keys=("predicted_5_10_from_reference_below_5","predicted_5_10_from_reference_5_10","predicted_5_10_from_reference_above_10")
        seq=[next(r for r in response if r["reference"]=="specdis" and r["scenario"]==name
                  and r["definition"]=="integrated_reference_and_prediction" and r["response"]==key) for key in keys]
        y,lo,hi=np.asarray([[float(r[k]) for r in seq] for k in ("estimate","lower95","upper95")])
        ax.errorbar(np.arange(3)+(j-1)*.16,y,yerr=np.maximum([y-lo,hi-y],0),fmt="o",ms=3,color=color,lw=.8,capsize=2)
    ax.set_xticks(range(3),("<5","5–10",">10"))
    ax.set(xlabel="Reference distance (kpc)",ylabel="Fraction assigned to 5–10 kpc",ylim=(0,.7))
    save(fig,"Fig05_population_migration",dict(**out,forward_matrix=matrix,unscaled_matrix=raw,luminosity_edges=edges),
         [r for r in response if r["definition"]=="integrated_reference_and_prediction"])


def deep():
    fig,a=figures(3,2,172)
    results={}
    rows=[]
    fields=("ELAIS-N1","E-COSMOS")
    nr=np.linspace(16,23,58)
    y=np.linspace(-7,7,57)
    yy2=np.linspace(-3.5,4.5,62)
    caches={field:array("deep",f"{field}_figure_inputs.npz") for field in fields}
    phot_hist={field:hist(t["r"],t["standardized"][:,0],nr,y) for field,t in caches.items()}
    mu_hist={field:hist(t["ext_r"],t["qrf_mu"]-t["prior_summaries"][0,0],nr,yy2)
             for field,t in caches.items()}
    photo_scale=lognorm(np.stack(list(phot_hist.values())))
    mu_scale=lognorm(np.stack(list(mu_hist.values())))
    for j,field in enumerate(fields):
        t=caches[field]
        r=t["r"]
        good=np.isfinite(t["standardized"][:,0])
        h=phot_hist[field]
        image(fig,a[0,j],nr,y,log_display(h),"Pairs per cell" if j==1 else None,norm=photo_scale)
        a[0,j].axhspan(-1,1,color=ORANGE,lw=0,alpha=.16)
        tr=trend(r[good],t["standardized"][good,0],np.arange(16,23.5,.5))
        if len(tr):
            a[0,j].plot(tr[:,0],tr[:,2],color=ORANGE,lw=.9)
        a[0,j].set(xlabel="Observed r (mag)",ylabel="Standardized g residual")
        a[0,j].set_title(f"{field}  ·  N={good.sum():,}",loc="right",fontsize=8)
        c=t["extra_colours"]
        z=t["global_label"]
        xx,yy=np.linspace(0,2.8,43),np.linspace(-1,3.5,45)
        col_ok=np.isfinite(c[:,:2]).all(axis=1)&(r>=20)
        col_tab=[]
        for key,label,color in ((1,"Stellar label",BLUE),(2,"Compact, other template",ORANGE),(3,"Extended",GREEN),(0,"Unknown",GRAY)):
            domain=col_ok&(z==key)
            h1=hist(c[domain,1],c[domain,0],xx,yy)
            col_tab.append(h1)
            arr=h1.T
            non=arr[arr>0]
            if len(non)>10:
                level=np.quantile(non,.8)
                if np.max(arr)>level:
                    a[1,j].contour((xx[1:]+xx[:-1])/2,(yy[1:]+yy[:-1])/2,arr,levels=[level],colors=[color],linewidths=.9)
                a[1,j].plot([],[],color=color,lw=.9,label=f"{label} · {domain.sum():,}")
        a[1,j].set(xlim=(xx[0],xx[-1]),ylim=(yy[0],yy[-1]),xlabel="Dereddened HSC g − i (mag)",ylabel="Observed CLAUDS u − HSC g (mag)")
        a[1,j].legend(loc="upper left",bbox_to_anchor=(.12,1.),fontsize=6.5)
        mu=t["qrf_mu"]-t["prior_summaries"][0,0]
        d=t["ext_r"]
        ext=np.isfinite(mu)
        h2=mu_hist[field]
        image(fig,a[2,j],nr,yy2,log_display(h2),"Pairs per cell" if j==1 else None,norm=mu_scale)
        a[2,j].axhline(0,color=GRAY,ls="--",lw=.65)
        for k, (label,color) in enumerate((("Original","black"),("Disk-rich",BLUE),("Halo-rich",ORANGE))):
            y2=t["qrf_mu"]-t["prior_summaries"][k,0]
            p=trend(d[ext],y2[ext],np.arange(16,23.5,.5))
            if len(p):
                a[2,j].plot(p[:,0],p[:,2],color=color,lw=1.,label=label)
        a[2,j].set(xlabel="Observed r (mag)",ylabel="Photdis − HSC modulus (mag)")
        a[2,j].set_title(f"Distance comparison  ·  N={ext.sum():,}",loc="right",fontsize=8)
        if j==0:
            a[2,j].legend(loc="lower right")
        results.update({field+"_phot_hist":h,field+"_colour_hist":np.asarray(col_tab),field+"_distance_hist":h2})
        rows.append(dict(field=field,phot_N=int(good.sum()),phot_y_outside=int((good&(abs(t["standardized"][:,0])>7.)).sum()),
                         distance_N=int(ext.sum()),modulus_residual_below=int((ext&(mu<yy2[0])).sum()),
                         modulus_residual_above=int((ext&(mu>yy2[-1])).sum())))
    save(fig,"Fig06_deep_field_constraints",dict(**results,r_edges=nr,standardized_residual_edges=y,gi_edges=xx,ug_edges=yy,
                                                  modulus_residual_edges=yy2),rows)


def gd1():
    t=array("systems","gd1_figure_inputs.npz")
    win=[v for v in table("systems","gd1_distance_windows.csv") if v["phi_lo"]=="-inf"]
    fig,a=figures(2,2,116)
    y=t["delta_mu_edges"]; x=t["phi_edges"]
    lim=Normalize(0,.65)
    temp=[]
    for j,group in enumerate(("thin","cocoon")):
        h=t[group+"_mass"]
        n=t[group+"_counts"]
        nuse=int(n.sum())
        z=np.divide(h,n[:,None]*np.diff(y),out=np.full_like(h,np.nan),where=n[:,None]>0)
        q=image(fig,a[0,j],x,y,z,"PDF density (mag⁻¹)" if j==1 else None,norm=lim)
        a[0,j].axhline(0,color=ORANGE,lw=.9)
        a[0,j].axhspan(float(t["reference_mu_low"]),float(t["reference_mu_high"]),color=ORANGE,alpha=.20,lw=0)
        a[0,j].set(xlabel="Stream longitude ϕ₁ (deg)",xlim=(-41,-10),ylim=(-3.2,3.2),ylabel="Δμ from the Jarvis track (mag)")
        a[0,j].set_title(f"{'Thin stream' if j==0 else 'Cocoon'}  ·  N={nuse}",loc="right",fontsize=8)
        rows=[row for row in win if row["group"]==group]
        w=np.array([float(row["relative_window"]) for row in rows])
        hard=np.array([float(row["narrow_hard"]) for row in rows])/nuse
        mass=np.array([float(row["narrow_pdf"]) for row in rows])/nuse
        a[1,j].plot(w*100,hard,color=QRF,label="Distance median")
        a[1,j].plot(w*100,mass,color=BLUE,label="Integrated PDF")
        a[1,j].axvline(10,color=GRAY,lw=.7,ls="--")
        a[1,j].set(xscale="log",xlim=(2,80),ylim=(0,1),xlabel="Fractional half-width around track (%)",ylabel="Fraction of admitted members")
        a[1,j].set_xticks([2,5,10,20,50,80],["2","5","10","20","50","80"])
        a[1,j].xaxis.set_minor_formatter(NullFormatter())
        b=next(row for row in rows if abs(float(row["relative_window"])-.1)<1e-9)
        a[1,j].text(.95,.09,f"5–10 kpc: {b['broad_hard']} hard, {float(b['broad_pdf']):.1f} PDF",
                     transform=a[1,j].transAxes,ha="right",fontsize=6.8)
        temp.extend(rows)
    a[1,0].legend(loc="upper left",bbox_to_anchor=(.15,1.))
    save(fig,"Fig07_gd1_full_pdf",t,temp)


def sky():
    p=FROZEN/"delivery"
    receipt=json.loads((p/"complete.json").read_text())
    raw=read(verified_input(p/"catalogue_sky.npz",p/"complete.json",receipt["output_sky_sha256"]))
    geometry=sum(read(FROZEN/f"area/{s}/area.npz",("deg2",))["deg2"].sum(axis=0) for s in ("north","south"))
    area=geometry[1]; deep=geometry[-1]
    NSIDE=int(raw["nside"])
    lam=np.linspace(-180,180,541); beta=np.linspace(-90,90,271)
    xx,yy=np.meshgrid((lam[1:]+lam[:-1])/2,(beta[1:]+beta[:-1])/2)
    ra,de=hp.Rotator(coord=("G","C"))(xx.ravel(),yy.ravel(),lonlat=True)
    ids=hp.ang2pix(NSIDE,ra,de,lonlat=True,nest=True).reshape(xx.shape)
    pdf=raw["layer_pdf_mass"].sum(axis=0)
    nums=(raw["states"].sum(axis=(0,1)),pdf[:3].sum(axis=0),pdf[3],pdf[4])
    figs, axs=figures(2,2,103,subplot_kw={"projection":"aitoff"})
    norm=LogNorm(1,3e4)
    table_rows=[]
    for j,(ax,h,label) in enumerate(zip(axs.ravel(),nums,("All PSF point sources","Within 2 kpc","2–5 kpc","5–10 kpc"))):
        z=np.divide(h,area,out=np.zeros(len(area)),where=area>0)
        q=ax.pcolormesh(np.deg2rad(-lam),np.deg2rad(beta),np.ma.masked_less_equal(z[ids],0),
                        cmap="viridis",norm=norm,rasterized=True)
        ax.set_longitude_grid(60)
        ax.set_latitude_grid(30)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda theta,_:f"{-round(np.rad2deg(theta))}°"))
        ax.tick_params(axis="both",labelsize=6.5)
        ax.set_title(f"{label}  ·  {h.sum():,.0f}",fontsize=8,pad=7)
        table_rows.append(dict(panel=label,sum_equivalent=h.sum(),area_deg2=area.sum(),
                               all_three_bands_5sigma_r23_area=deep.sum(),not_mapped_without_area=h[area<=0].sum()))
    figs.colorbar(q,ax=axs.ravel().tolist(),label="Point sources or PDF equivalents per square degree",pad=.026,fraction=.04)
    save(figs,"FigA1_sky_footprint",dict(counts=np.asarray(nums),area=area,depth23=deep,pixel=ids,lon=lam,lat=beta),table_rows)


def seam():
    t=array("seam","seam_figure_inputs.npz")
    rows=table("seam","seam_strata.csv")
    fig,a=figures(2,3,124)
    xx=np.linspace(16,23,61)
    yy=np.linspace(-.45,.45,52)
    c_edges=np.linspace(-.35,2.3,54)
    v={}
    good=(t["phot_r"]>=16)&(t["phot_r"]<23)
    delta=t["phot_delta"]
    r_hist=[hist(t["phot_r"][good],delta[good,j],xx,yy) for j in range(3)]
    colour_delta=(delta[:,0]-delta[:,1],delta[:,1]-delta[:,2])
    colour_hist=[hist(t["phot_colour"][good],d[good],c_edges,yy) for d in colour_delta]
    density_scale=lognorm(np.concatenate([h.ravel() for h in [*r_hist,*colour_hist]]))
    for j,band in enumerate(("g","r","z")):
        x=t["phot_r"]
        d=delta[:,j]
        ax=a[0,j]
        p=image(fig,ax,xx,yy,log_display(r_hist[j]),norm=density_scale)
        s=trend(x,d,np.arange(16,23.5,.5))
        ax.fill_between(s[:,0],s[:,1],s[:,3],color=ORANGE,alpha=.26,lw=0)
        ax.plot(s[:,0],s[:,2],color=ORANGE,lw=.9)
        ax.axhline(0,color=GRAY,lw=.7)
        ax.set(xlabel="South observed r (mag)",ylabel=f"Δ{band} (mag)")
        ax.set_title(f"{band}  ·  N={good.sum():,}",loc="right")
        v[band+"_density"]=r_hist[j]
    for j,label in enumerate(("g − r","r − z")):
        ax=a[1,j]
        image(fig,ax,c_edges,yy,log_display(colour_hist[j]),norm=density_scale)
        s=trend(t["phot_colour"][good],colour_delta[j][good],np.linspace(-.35,2.3,15))
        ax.fill_between(s[:,0],s[:,1],s[:,3],color=ORANGE,alpha=.26,lw=0)
        ax.plot(s[:,0],s[:,2],color=ORANGE,lw=.9)
        ax.axhline(0,color=GRAY,lw=.7)
        ax.set(xlabel="South dereddened g − r (mag)",ylabel=f"Δ({label}) (mag)")
        ax.set_title(f"Colour  ·  N={good.sum():,}",loc="right")
        v[f"colour_residual_{j}"]=colour_hist[j]
    fig.colorbar(p,ax=[*a[0,:],*a[1,:2]],label="Pairs per cell",pad=.023,fraction=.043)
    ax=a[1,2]
    ids=np.unique(t["block"])
    edges=[-np.inf,16,18,20,21,22,23]
    mids=[]
    for left,right in zip(edges[:-1],edges[1:]):
        j=(t["r"]>=left)&(t["r"]<right)
        mids.append(float(np.median(t["r"][j])))
    coords=dict(zip(edges[:-1],mids))
    overall=[r for r in rows if r["scope"]=="distance" and r["statistic"]=="all"]
    x_all=[coords[float(r["r_lower"])] for r in overall]
    lo=[float(r["lower95"]) for r in overall]
    hi=[float(r["upper95"]) for r in overall]
    ax.fill_between(x_all,lo,hi,color=GRAY,alpha=.24,lw=0)
    for block, color in zip(ids,(BLUE,GREEN,ORANGE)):
        matched=[r for r in rows if r["scope"]=="distance" and r["statistic"]=="sky_block" and int(r["stratum"])==block]
        pos=[coords[float(r["r_lower"])] for r in matched]
        y2=[float(r["median"]) for r in matched]
        ax.plot(pos,y2,color=color,marker="o",ms=2.4,lw=.8,label=f"Block {block}")
    ax.axhline(-.05,color=GRAY,ls=":",lw=.65)
    ax.axhline(.05,color=GRAY,ls=":",lw=.65)
    ax.set(xlabel="South observed r (mag)",ylabel="North − south modulus (mag)",xlim=(min(14.,min(x_all)-.2),23))
    ax.set_title(f"Distance  ·  N={len(t['r']):,}",loc="right",fontsize=8)
    ax.legend(loc="upper left",bbox_to_anchor=(.13,1.),fontsize=6.3)
    save(fig,"FigA2_photometric_seam",dict(**v,observed_r_edges=xx,residual_edges=yy,observed_colour_edges=c_edges),rows)


STAGES=("coverage","references","systems","population","deep","seam")
PLATES=(information,comparison,conditional,sequence,population,deep,gd1,sky,seam)


def run():
    DEST.mkdir(parents=True,exist_ok=True)
    lock=check_templates()
    inputs={stage:sha(RESULT/stage/"complete.json") for stage in STAGES}
    inputs.update(style_lock=lock,renderer=sha(DEST_SCRIPT),production_audit=sha(FROZEN/"delivery/complete.json"))
    with mpl.rc_context(PAPER):
        for draw in PLATES:
            draw()
            print("Rendered",draw.__name__,flush=True)
    finish("figures",inputs,["Seven paper groups and two appendix groups at 178 mm. Vector types and rasterized densities.",
          "Each bottom table or array is bound to the frozen scientific receipt."])
    

if __name__=="__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    run()
