"""Render the three publication comparison plates directly from measured source tables."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, LogLocator
from photdis_advisor_figures import FIG_STYLE,save
from photdis_figure_style import BLUE,GREEN,ORANGE
from photdis_closeout_common import quantile

REPO=Path(__file__).resolve().parents[2]
TAB=REPO/"manifests/physical_priors_20261202"
OUT=REPO/"figures/physical_priors_20261202"
PURPLE="#7a439b"
STYLE={"C":(".62",":"),"CM":(BLUE,"--"),"G":(GREEN,"-"),"K":(PURPLE,"-."),"H":(PURPLE,"--")}
BOX=[(1,1,"0.0–0.5","0.0–0.3"),(2,2,"0.5–0.8","0.3–0.6"),(3,3,"0.8–1.4","0.6–1.0")]
limits=[]


def read(name):
    return pd.read_csv(TAB/(name+".csv.gz"))


def handles(names):
    return [Line2D([],[],c=STYLE[n][0],ls=STYLE[n][1],label=n,lw=1.6) for n in names]


def trends(ax,d,x,y,bins,color,ls,shade=False):
    values=[]
    for a,b in zip(bins[:-1],bins[1:]):
        g=d[(d[x]>=a)&(d[x]<b)&np.isfinite(d[y])]
        if len(g)<6:values.append([(a+b)/2,*[np.nan]*3]);continue
        values.append([quantile(g[x].values,g.weight.values,[.5])[0],
                       *quantile(g[y].values,g.weight.values,[.16,.5,.84])])
    x,lo,mid,hi=np.array(values).T
    if shade:ax.fill_between(x,lo,hi,color=color,alpha=.09,lw=0)
    ax.plot(x,mid,color=color,ls=ls,lw=1.45)


def density(ax,d,x,y,xe,ye,name,meshes):
    h,*_=np.histogram2d(d[x],d[y],bins=(xe,ye),weights=d.weight)
    image=ax.pcolormesh(xe,ye,np.ma.masked_less_equal(h.T,0),norm=LogNorm(1,max(2,h.max())),cmap="Greys",rasterized=True)
    meshes.append(image)
    outside=(d[x]<xe[0])|(d[x]>xe[-1])|(d[y]<ye[0])|(d[y]>ye[-1])
    limits.append(dict(panel=name,n=len(d),x_min=xe[0],x_max=xe[-1],y_min=ye[0],y_max=ye[-1],
                       outside_weight_fraction=np.average(outside,weights=d.weight)))
    ax.set_xlim(xe[0],xe[-1]);ax.set_ylim(ye[0],ye[-1])


def count_scale(fig,meshes):
    top=max(float(h.norm.vmax) for h in meshes)
    for h in meshes:h.set_clim(1,top)
    cax=fig.add_axes([.923,.24,.012,.48])
    bar=fig.colorbar(meshes[0],cax=cax,ticks=LogLocator(base=10,numticks=4))
    bar.set_label("Weighted sources per bin",fontsize=7.5)
    bar.ax.tick_params(labelsize=6.5)


def luminosity():
    a,b,c=map(read,("local_conditional_lf","reference_lf","observed_lf"))
    resp=read("gaia_response")
    fig,axes=plt.subplots(2,2,figsize=np.array([180,124])/25.4)
    fig.subplots_adjust(left=.095,right=.976,bottom=.102,top=.879,wspace=.30,hspace=.52)
    traces=[("Thin disk",BLUE,"-"),("Thick disk",ORANGE,"--"),("Halo",PURPLE,"-."),("Eligible references",".17","-"),("Observed faint, G",GREEN,":")]
    x=np.arange(-9.875,20.75,.25)
    for ax,(gr,rz,s,t) in zip(axes.flat,BOX):
        aa=a[(a.gr==gr)&(a.rz==rz)];bb=b[(b.gr==gr)&(b.rz==rz)];cc=c[(c.gr==gr)&(c.rz==rz)&(c.model=="G")]
        dfs=[aa[aa.component==k].groupby("Mg").weight.sum() for k in ("thin","thick","halo")]
        dfs += [bb.groupby("Mg").eligible.sum(),cc.groupby("Mg").conditional.sum()]
        ranges=[]
        for series in dfs:
            counts=series.reindex(np.arange(1,len(x)+1),fill_value=0).values
            ranges.append(np.interp([.001,.999],counts.cumsum()/counts.sum(),x))
        xmin=np.floor(min(pair[0] for pair in ranges)-.3)
        xmax=np.ceil(max(pair[1] for pair in ranges)+.3)
        for (name,color,ls),series in zip(traces,dfs):
            v=series.reindex(np.arange(1,len(x)+1),fill_value=0).values/series.sum()
            ax.step(x,v/.25,where="mid",c=color,ls=ls,lw=1.25,alpha=.96)
            limits.append(dict(panel=f"LF {gr},{rz} {name}",x_min=xmin,x_max=xmax,
                              outside_weight_fraction=1-v[(x>=xmin)&(x<=xmax)].sum()))
        ax.set(xlim=(xmin,xmax),xlabel=r"Absolute $M_g$ (mag)",ylabel=r"Probability per mag",
               title=f"$g-r$ {s}   ·   $r-z$ {t}")
        ax.set_ylim(bottom=0);ax.yaxis.set_major_locator(MaxNLocator(4))
    ax=axes.flat[-1]
    x=np.array([.25,.75,1.5,2.6667,4.1667,7.5,15.])
    for cond,col,label in [(resp.error_bin<=1,BLUE,r"$\sigma_\varpi<0.025$ mas"),(resp.error_bin.isin([2]),ORANGE,"0.025–0.05 mas"),(resp.error_bin>=3,PURPLE,r"$\geq0.05$ mas")]:
        # Use one spectroscopic channel to avoid counting stars common to both twice.
        z=resp[cond&(resp.channel=="specdis")].groupby("distance").sum(numeric_only=True).reindex(range(7))
        ax.plot(x,z.geom/z.n,color=col,label=label,lw=1.25);ax.plot(x,z.accept/z.n,ls=":",color=col,lw=1.15)
    ax.set(xscale="log",ylim=(-.03,1.03),xlabel="SpecDis reference distance (kpc)",ylabel="Gaia qualification fraction",
           title="Measured (solid) and 20σ model (dotted)")
    ax.legend(fontsize=6.2,frameon=False)
    fig.legend(handles=[Line2D([],[],c=co,ls=l,label=n) for n,co,l in traces],loc="upper center",ncol=5,fontsize=7.2,frameon=False)
    save(fig,OUT,"P1_luminosity_selection")


def cluster():
    a=read("cluster_plot");fig=plt.figure(figsize=np.array([180,145])/25.4)
    grid=fig.add_gridspec(2,2,left=.085,right=.901,bottom=.09,top=.91,wspace=.25,hspace=.36)
    meshes=[]
    for j,s in enumerate(("NGC_6362","M13","M30","M92")):
        d=a[a.system==s]; g=d[d.model=="C"]
        inner=grid[j//2,j%2].subgridspec(2,1,height_ratios=[3.3,1],hspace=.075)
        ax=fig.add_subplot(inner[0]);lower=fig.add_subplot(inner[1],sharex=ax)
        rmin=np.floor(d.r.min()*2)/2; xe=np.linspace(rmin,21,91)
        # Central display with explicit full-tail accounting for every overplotted model.
        lo,hi=quantile(d.residual.values,d.weight.values,[.025,.975]);lo=min(-.2,lo)-.1;hi=max(.2,hi)+.1
        bins=np.arange(rmin,21.01,.25)
        centers=[quantile(v.residual.values,v.weight.values,[.5])[0]
                 for _,v in d.groupby(["model",pd.cut(d.r,bins,right=False)],observed=True) if len(v)>=6]
        lo=min(lo,min(centers)-.12);hi=max(hi,max(centers)+.12)
        density(ax,g,"r","residual",xe,np.linspace(lo,hi,101),s+" C",meshes)
        zoom=ax.inset_axes([.665,.12,.295,.32])
        zoom.set_facecolor("white")
        zoom.tick_params(axis="both",labelsize=5.3,pad=1,length=2)
        zoom.set_xticks([20,21]);zoom.set_xlim(20,21)
        zoom.yaxis.set_major_locator(MaxNLocator(3,prune="both"))
        for m,(color,ls) in STYLE.items():
            if m=="H":continue
            f=d[d.model==m]; bins=np.arange(rmin,21.01,.25)
            trends(ax,f,"r","residual",bins,color,ls,m=="K")
            trends(lower,f,"r","half",bins,color,ls)
            trends(zoom,f,"r","residual",np.linspace(20,21,6),color,ls)
            limits.append(dict(panel=s+" "+m,n=len(f),y_min=lo,y_max=hi,
                               outside_weight_fraction=np.average((f.residual<lo)|(f.residual>hi),weights=f.weight)))
        ax.axhline(0,color=".36",lw=.55);ax.tick_params(labelbottom=False)
        ax.set_title(s.replace("_"," "),loc="left");ax.yaxis.set_major_locator(MaxNLocator(5,prune="lower"))
        lower.set_ylim(-.08,1.12);lower.set_yticks([0,.5,1]);lower.set_xlabel(r"Observed $r$ (mag)")
        if j%2==0:ax.set_ylabel(r"$\mu_{50}-\mu_{\rm cluster}$ (mag)");lower.set_ylabel(r"$P_{\pm0.5}$")
    fig.legend(handles=handles(("C","CM","G","K")),ncol=4,loc="upper center",frameon=False)
    count_scale(fig,meshes)
    save(fig,OUT,"P2_cluster_distances")


def deep():
    a=read("deep_plot"); parent=pd.read_csv(TAB/"hsc_parent.csv");fig=plt.figure(figsize=np.array([180,123])/25.4)
    grid=fig.add_gridspec(3,2,left=.115,right=.901,bottom=.10,top=.84,wspace=.24,hspace=.09,height_ratios=[2,1,1])
    meshes=[]
    sub=a[(a.model=="G")&(a.band=="i")]
    yl=quantile(sub.delta_mu.values,sub.weight.values,[.01,.99]);yl=[min(-.55,yl[0])-.05,max(.55,yl[1])+.05]
    for j,field in enumerate(("ELAIS-N1","E-COSMOS")):
        ax=fig.add_subplot(grid[0,j]);d=sub[sub.field==field]
        density(ax,d,"r","delta_mu",np.linspace(20,23,65),np.linspace(*yl,80),field+" delta",meshes)
        trends(ax,d,"r","delta_mu",np.arange(20,23.001,.15),PURPLE,"-")
        ax.axhline(0,color=".4",lw=.6);ax.tick_params(labelbottom=False)
        sums=parent[(parent.field==field)&(parent.low>=20)].sum(numeric_only=True)
        ax.set_title(f"{field}    •    {len(d):,} evaluated\n{sums.i_compact:,} compact / {sums.matched:,} matched",fontsize=8.3)
        if j==0:ax.set_ylabel(r"$\mu_{50,H}-\mu_{50,G}$ (mag)")
        for i,band in enumerate(("i","y")):
            rail=fig.add_subplot(grid[i+1,j],sharex=ax)
            dd=a[(a.field==field)&(a.band==band)&a.valid]
            g=dd[dd.model=="G"]; ylo,yhi=quantile(dd.normalized_residual.values,dd.weight.values,[.025,.975])
            density(rail,g,"r","normalized_residual",np.linspace(20,23,61),np.linspace(ylo,yhi,65),field+" "+band,meshes)
            for m in ("G","H"):
                trends(rail,dd[dd.model==m],"r","normalized_residual",np.arange(20,23.001,.15),*STYLE[m])
            rail.axhline(0,color=".4",lw=.55);rail.yaxis.set_major_locator(MaxNLocator(4,prune="both"))
            if j==0:rail.set_ylabel(r"$\Delta f_"+band+r"/\sigma_{\rm obs}$")
            if i==1:rail.set_xlabel(r"Observed $r$ (mag)")
            else:rail.tick_params(labelbottom=False)
    fig.legend(handles=handles(("G","H")),ncol=2,loc="upper center",frameon=False)
    count_scale(fig,meshes)
    save(fig,OUT,"P3_deep_held_bands")


if __name__=="__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    with plt.rc_context(FIG_STYLE):
        luminosity();cluster();deep()
    pd.DataFrame(limits).to_csv(OUT/"display_windows.csv",index=False)
