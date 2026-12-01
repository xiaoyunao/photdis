"""Render the advisor comparison plates from their same-source science tables."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import LogLocator, MaxNLocator
import numpy as np

from photdis_advisor_closeout import z_read, receipt_read
from photdis_advisor_roster import CONFIG
from photdis_closeout_common import csv_rows, read, sha, save_json
from photdis_figure_style import BLUE, ORANGE, GREEN, STYLE


REPO = Path(__file__).resolve().parents[1]
STYLE_LOCK = REPO/"configs/v3_10_figure_style.json"
MODELS = (("C",BLUE,"-"),("CM",ORANGE,"--"),("CME",GREEN,"-."))
FIG_STYLE = {**STYLE, "font.size":8, "axes.titlesize":9, "axes.labelsize":8.5,
             "xtick.labelsize":7.5,"ytick.labelsize":7.5,"legend.fontsize":8,"pdf.fonttype":42,
             "xtick.direction":"in","ytick.direction":"in","axes.grid":False}


def load_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def save(fig,out,key):
    fig.savefig(out/f"{key}.pdf")
    fig.savefig(out/f"{key}.png",dpi=300)
    plt.close(fig)


def trend(ax,r,y,edges,name,color,style,system,y_kind):
    data=[]
    points=[]
    for lo,hi in zip(edges[:-1],edges[1:]):
        j=(r>=lo)&(r<hi)&np.isfinite(y)
        values=y[j]
        q=np.quantile(values,[.16,.50,.84]) if len(values) else [np.nan]*3
        x=np.median(r[j]) if len(values) else (lo+hi)/2
        data.append(dict(system=system,quantity=y_kind,model=name,r_lower=lo,r_upper=hi,
                         x_median=x,n=len(values),q16=q[0],median=q[1],q84=q[2]))
        points.append([x,*q,len(values)])
    x,lower,mid,upper,n=np.array(points).T
    ample=n>=20
    ax.fill_between(x,lower,upper,where=ample,color=color,alpha=.13,linewidth=0)
    ax.plot(x,np.where(ample,mid,np.nan),ls=style,lw=1.2,color=color)
    ax.scatter(x[ample],mid[ample],s=11,color=color,lw=0,zorder=5)
    weak=(n>0)&~ample
    ax.scatter(x[weak],mid[weak],s=15,facecolor="white",edgecolor=color,lw=.65,zorder=5)
    return data


def sequence(root,out):
    role="fixed_review_clusters"
    sample=read(root/"statistics"/role/"cluster_source_curves.npz")
    assert (sample["TYPE"]==b"PSF").all()
    scores=json.loads((root/"statistics/fixed_review_fields/global_scores.json").read_text())
    use_cme=next(q for q in scores if q["contrast"]=="CME-CM" and q["selection"]=="optical_errors")["passed"]
    models=MODELS if use_cme else MODELS[:2]
    fig=plt.figure(figsize=np.array([180,145])/25.4)
    grid=fig.add_gridspec(2,2,left=.082,right=.904,top=.9,bottom=.092,hspace=.30,wspace=.24)
    scope=("NGC_6362","M13","M30","M92")
    records,summaries,limits = [],[],[]
    support=np.logical_and.reduce([sample[f"{n}_support"] for n,_,_ in models])
    support &= sample["M_support"]
    plots=[]
    for g in scope:
        use=support & (sample["system"]==g)
        r=sample["r"][use]
        values=[sample[f"{n}_mu"][use,2]-sample["mu_ref"][use] for n,_,_ in models]
        if len(r):
            lo=np.floor(np.min(r)*4)/4
            qlo,qhi=np.quantile(np.concatenate(values),[.02,.98])
            bins=np.arange(lo,21.001,.25)
            populated=[(r>=l)&(r<h) for l,h in zip(bins[:-1],bins[1:])]
            medians=[np.median(y[keep]) for y in values for keep in populated if keep.sum()>=20]
            ylo=min(-.15,qlo-.12, min(medians,default=0)-.18)
            yhi=max(.15,qhi+.12, max(medians,default=0)+.18)
        else:
            lo,ylo,yhi=20.,-1.,1.
        xe,ye=np.linspace(lo,21,1+max(20,int((21-lo)*15))),np.linspace(ylo,yhi,91)
        hh,*_=np.histogram2d(r,values[0],bins=(xe,ye))
        plots.append((use,r,values,xe,ye,hh))
    vmax=max(2,max(h.max() for *_,h in plots))
    for j,(g,data) in enumerate(zip(scope,plots)):
        use,r,values,xe,ye,hh=data
        internal=grid[j//2,j%2].subgridspec(2,1,height_ratios=(3.3,1),hspace=.045)
        ax=fig.add_subplot(internal[0])
        rail=fig.add_subplot(internal[1],sharex=ax)
        img=ax.pcolormesh(xe,ye,np.ma.masked_less(hh.T,1),cmap="Greys",norm=LogNorm(1,vmax),rasterized=True)
        ax.set_title(g.replace("_"," "),loc="left")
        ax.axhline(0.,color=".38",lw=.6,zorder=2)
        ax.set_ylim(ye[0],ye[-1])
        ax.set_xlim(xe[0],21)
        rail.set_ylim(-.04,1.04)
        rail.set_yticks([0,.5,1])
        rail.grid(axis="y",alpha=.18)
        rail.set_xlabel(r"Common observed $r$ (mag)")
        ax.tick_params(labelbottom=False)
        ax.yaxis.set_major_locator(MaxNLocator(5,prune="lower"))
        if j%2==0:
            ax.set_ylabel(r"$\Delta\mu$ (mag)")
            rail.set_ylabel(r"$P_{\pm0.5}$")
        bins=np.arange(xe[0],21.001,.25)
        for (name,color,style),y in zip(models,values):
            m=sample[f"{name}_halfmag"][use]
            records+=trend(ax,r,y,bins,name,color,style,g,"distance_modulus_residual")
            records+=trend(rail,r,m,bins,name,color,style,g,"PDF mass within 0.5 mag")
            outside=float(np.mean((y<ye[0])|(y>ye[-1]))) if len(y) else None
            limits.append(dict(system=g,model=name,common_n=len(r),r_min=xe[0],r_max=21.,
                               y_min=ye[0],y_max=ye[-1],fraction_y_outside=outside))
            idx=np.flatnonzero(use)
            for z,k in enumerate(idx):
                summaries.append(dict(system=g,ls_id=int(sample["ls_id"][k]),source_id=int(sample["source_id"][k]),
                                      model=name,TYPE="PSF",common_observed_r=r[z],phase=sample["phase"][k],
                                      original_phase=sample["published_phase"][k],
                                      reference_mu=sample["mu_ref"][k],reference_sigma_mu=sample["reference_sigma"][k],
                                      median_mu=sample[f"{name}_mu"][k,2],within_half_mag=m[z],delta_mu=y[z]))
    handles=[plt.Line2D([],[],c=color,ls=style,label={"C":"Colours","CM":"Colours + magnitude","CME":"Colours + magnitude + errors"}[n])
             for n,color,style in models]
    fig.legend(handles=handles,loc="upper center",bbox_to_anchor=(.495,.985),ncol=len(models),frameon=False)
    cax=fig.add_axes([.920,.215,2.5/180,.56])
    bar=fig.colorbar(img,cax=cax,ticks=LogLocator(base=10,numticks=5))
    bar.set_label("Members per bin")
    save(fig,out,"G1_cluster_magnitude")
    csv_rows(out/"G1_cluster_trends.csv",records)
    csv_rows(out/"G1_cluster_members.csv",summaries)
    csv_rows(out/"G1_plot_limits.csv",limits)


def wise(root,out):
    role="fixed_review_fields"
    p,_=receipt_read(root,role)
    names=("W-C","W-C1","W-C12")
    z={n:z_read(root,role,n,p) for n in names}
    use=p["q12"] & (p["chosen"]>=0) & np.logical_and.reduce([v["supported"] for v in z.values()])
    if not use.any():
        return
    tab={n:np.full(len(use),np.nan) for n in names}
    for n,v in z.items():
        tab[n][v["row"]]=v["mu"][:,2]
    ref=p["label_mu"][use]
    residual=np.concatenate([tab[n][use]-ref for n in names])
    drawn=np.concatenate([ref,*[tab[n][use] for n in names]])
    le,re=np.quantile(drawn,[.001,.999])
    le,re=np.floor(le),np.ceil(re)
    dy=np.quantile(residual,[.005,.995])
    dy=np.floor(min(-.5,dy[0])),np.ceil(max(.5,dy[1]))
    bins=np.linspace(le,re,143)
    grid=np.linspace(dy[0],dy[1],117)
    values=[np.histogram2d(ref,tab[n][use],bins=(bins,bins))[0] for n in names]
    short=[np.histogram2d(ref,tab[n][use]-ref,bins=(bins,grid))[0] for n in names]
    norm=LogNorm(1,max(2,max(m.max() for m in values+short)))
    fig=plt.figure(figsize=np.array([180,83])/25.4)
    cols=fig.add_gridspec(2,3,left=.079,right=.902,top=.92,bottom=.18,hspace=.045,wspace=.12,height_ratios=(3.3,1))
    source=[]
    for k,(model,title) in enumerate(zip(names,("Optical colours","Optical colours + W1","Optical colours + W1 and W2"))):
        ax=fig.add_subplot(cols[0,k])
        rail=fig.add_subplot(cols[1,k],sharex=ax)
        img=ax.pcolormesh(bins,bins,np.ma.masked_less(values[k].T,1),cmap="Greys",norm=norm,rasterized=True)
        rail.pcolormesh(bins,grid,np.ma.masked_less(short[k].T,1),cmap="Greys",norm=norm,rasterized=True)
        ax.plot([le,re],[le,re],ls="--",c=BLUE,lw=.8)
        rail.axhline(0,ls="--",c=BLUE,lw=.8)
        ax.set_title(title)
        ax.tick_params(labelbottom=False)
        rail.set_xlabel(r"Reference $\mu$ (mag)")
        if k:
            ax.tick_params(labelleft=False)
            rail.tick_params(labelleft=False)
        else:
            ax.set_ylabel(r"Photometric $\mu_{50}$ (mag)")
            rail.set_ylabel(r"$\Delta\mu$")
        ax.set(xlim=(le,re),ylim=(le,re))
        rail.set_ylim(dy)
        rail.yaxis.set_major_locator(MaxNLocator(3))
        for i in np.flatnonzero(use):
            source.append(dict(model=model,TYPE="PSF",ls_id=int(p["ls_id"][i]),reference_code=int(p["chosen"][i]),
                               reference_mu=p["label_mu"][i],prediction_mu50=tab[model][i],weight=p["weight"][i]))
    fig.colorbar(img,cax=fig.add_axes([.921,.22,2.5/180,.655]),ticks=LogLocator(base=10,numticks=5)).set_label("Sources per bin")
    save(fig,out,"G2_WISE_distance_comparison")
    csv_rows(out/"G2_WISE_common_sources.csv",source)
    np.savez_compressed(out/"G2_WISE_plot_grid.npz",mu_edges=bins,residual_edges=grid,
                        main_density=np.stack(values),residual_density=np.stack(short))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--wise",action="store_true")
    args=parser.parse_args()
    assert sha(REPO/"scripts/photdis_figure_style.py")==json.loads(STYLE_LOCK.read_text())["files"]["scripts/photdis_figure_style.py"]
    args.output.mkdir(parents=True,exist_ok=True)
    with plt.rc_context(FIG_STYLE):
        sequence(args.root,args.output)
        if args.wise:
            wise(args.root,args.output)
    save_json(args.output/"figure_receipt.json",dict(protocol=sha(CONFIG),style_lock=sha(STYLE_LOCK),entry=sha(Path(__file__)),
              output={p.name:sha(p) for p in args.output.iterdir() if p.is_file() and p.name!="figure_receipt.json"}))
