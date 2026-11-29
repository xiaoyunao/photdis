"""Render the Photdis Final v2 plates from versioned compact evidence."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import ticker
from matplotlib.colors import LogNorm, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
from scipy.ndimage import gaussian_filter

REPO = Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.family":"STIXGeneral","mathtext.fontset":"stix","font.size":9,
    "axes.labelsize":9,"axes.titlesize":9,"xtick.labelsize":8,"ytick.labelsize":8,
    "legend.fontsize":7.5,"axes.linewidth":.65,"xtick.direction":"in","ytick.direction":"in",
    "xtick.major.size":2.8,"ytick.major.size":2.8,"pdf.fonttype":42,"figure.facecolor":"white"})
BLUE, TEAL, RED, ORANGE, PURPLE, GREY = "#28649b", "#168575", "#c84126", "#d16d19", "#8248a2", "#686868"
SCENARIO = (("empirical", "Empirical", "#222222"),("disk_rich","Disk-rich",BLUE),("halo_rich","Halo-rich",ORANGE))
METHOD = (("qrf","Photdis",RED,"-"),("simple","Colour grid",BLUE,"--"),("bj","Bailer-Jones",TEAL,"-."))
Q = [ .16,.5,.84 ]


def read(path):
    with np.load(path,allow_pickle=False) as data:
        return {k:data[k] for k in data.files}


def records(path):
    with open(path,newline="") as stream:
        return list(csv.DictReader(stream))


def write(path,rows):
    fields=list(dict.fromkeys(key for row in rows for key in row))
    with open(path,"w",newline="") as stream:
        writer=csv.DictWriter(stream,fields,lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def steps(lo,hi,d):
    return np.arange(round((hi-lo)/d)+1,dtype=float)*d+lo


def hist(x,y,xb,yb,w=None):
    return np.histogram2d(x,y,(xb,yb),weights=w)[0]


def ess(w):
    return w.sum()**2/(w@w) if np.any(w) else 0


def wq(q,x,w):
    if not len(x):
        return np.full_like(q,np.nan,dtype=float)
    positive=w>0
    x,w=x[positive],w[positive]
    i=np.argsort(x,kind="stable")
    w=w[i]
    return np.interp(q,(np.cumsum(w)-w/2)/w.sum(),x[i])


def profile(x,y,bins,w=None,n=20,effective=0,blocks=None):
    if w is None:
        w=np.ones(len(x))
    rows=[]
    for lo,hi in zip(bins[:-1],bins[1:]):
        j=(x>=lo)&(x<hi)&np.isfinite(y)&(w>0)
        nobs, neff = j.sum(),ess(w[j])
        if nobs<n or neff<effective:
            continue
        med=wq(Q,y[j],w[j])
        ci=[np.nan,np.nan]
        if blocks is not None:
            labels, inv=np.unique(blocks[j],return_inverse=True)
            counts=np.random.default_rng(20261129).multinomial(len(labels),np.full(len(labels),1/len(labels)),384)
            bz=y[j]
            ww=w[j]
            ci=np.quantile([wq([.5],bz,g[inv]*ww)[0] for g in counts],[.025,.975])
        rows.append([wq([.5],x[j],w[j])[0],*med,nobs,neff,*ci])
    return np.asarray(rows).reshape(-1,8)


def audit(name,x,y,xlim,ylim,w=None):
    if w is None:
        w=np.ones(len(x))
    j=np.isfinite(x)&np.isfinite(y)&np.isfinite(w)
    x,y,w=x[j],y[j],w[j]
    limits=(x<xlim[0],x>xlim[1],y<min(ylim),y>max(ylim))
    masks=(np.ones(len(x),bool),~np.logical_or.reduce(limits),*limits)
    return dict(panel=name,**{f'N_{key}':int(q.sum()) for key,q in
        zip(("total","display","xlow","xhigh","ylow","yhigh"),masks)},**{f'weight_{key}':w[q].sum()
        for key,q in zip(("total","display","xlow","xhigh","ylow","yhigh"),masks)})


def figure(height):
    return plt.figure(figsize=(178/25.4,height/25.4))


def ax_mm(fig,left,bottom,width,height,**kw):
    h=fig.get_figheight()*25.4
    return fig.add_axes((left/178,bottom/h,width/178,height/h),**kw)


def bar(fig,mappable,left,bottom,height,label=None,extend="neither",fmt=None):
    cax=ax_mm(fig,left,bottom,1.4,height,label="colorbar:"+str(len(fig.axes)))
    cb=fig.colorbar(mappable,cax=cax,extend=extend,format=fmt)
    cb.ax.tick_params(labelsize=8,pad=1.5,length=2)
    if label:
        cb.set_label(label,labelpad=2)
    return cb


def letter(ax,s,xy=(.035,.96)):
    ax.text(*xy,f"({s})",ha="left",va="top",transform=ax.transAxes,fontsize=9,zorder=30,
            bbox={"facecolor":"white","edgecolor":"none","alpha":.88,"pad":1})


def line(ax,v=0,vertical=False,**kw):
    f=ax.axvline if vertical else ax.axhline
    style={"color":GREY,"lw":.7,"ls":"--","zorder":3}
    style.update(kw)
    return f(v,**style)


def density(ax,xb,yb,z,norm,cmap="viridis",positive=True):
    data=np.ma.masked_where((z<=0)|~np.isfinite(z) if positive else ~np.isfinite(z),z)
    return ax.pcolormesh(xb,yb,data.T,cmap=cmap,norm=norm,shading="flat",rasterized=True,zorder=1)


def logc(hists,percent=.995):
    vals=np.concatenate([h[h>0] for h in hists])
    low=max(1.,np.min(vals))
    return LogNorm(low,max(low*1.1,np.quantile(vals,percent)))


def sat(h,norm):
    m=h>norm.vmax
    return dict(saturated_cells=int(m.sum()),positive_cells=int((h>0).sum()),saturated_weight=float(h[m].sum()))


def save(fig,out,name,data,rows):
    fig.savefig(out/f"{name}.pdf",dpi=450)
    fig.savefig(out/f"{name}.png",dpi=300)
    plt.close(fig)
    np.savez_compressed(out/f"{name}.npz",**data)
    write(out/f"{name}.csv",rows)


def h_audit(name,x,y,n,w,xlim,ylim):
    a,b=np.meshgrid(x,y,indexing="ij")
    result=audit(name,np.repeat(a.ravel(),n.ravel().astype(int)),np.repeat(b.ravel(),n.ravel().astype(int)),xlim,ylim)
    weighed=audit(name,a.ravel(),b.ravel(),xlim,ylim,w.ravel())
    return {**result,**{k:v for k,v in weighed.items() if k.startswith("weight_")}}


def information(cache,analysis,out):
    t=read(cache/"figures/Fig01_information_domain.npz")
    fig=figure(116)
    title=("Observed sample","Distance-PDF support","Distance references","Training luminosity branches")
    rows=[]
    exact_file=analysis/"coverage/figure1_exact_windows.csv"
    exact={r["panel"]:r for r in records(exact_file)} if exact_file.is_file() else {}
    for i,(key,nkey) in enumerate((("S_weight","S_n"),("pdf_fraction","support_n"),("ref_weight","ref_count"),("train_weight","train_count"))):
        x,y=(t["r_edges"],t["colour_edges"]) if i<3 else (t["colour_edges"],t["abs_edges"])
        w=t[key]
        value=np.divide(t["support_weight"],t["S_weight"],out=np.full_like(w,np.nan),where=t["S_weight"]>0) if i==1 else w
        norm=Normalize(0,1) if i==1 else logc([w])
        a=[14,101][i%2]
        b=[68,13][i//2]
        ax=ax_mm(fig,a,b,62,39)
        m=density(ax,x,y,value,norm,positive=i!=1)
        bar(fig,m,a+63.2,b,39,["IPW per cell","Fraction with PDF","Reference IPW per cell","Training IPW per cell"][i],
            "max" if i!=1 else "neither")
        ax.set_title(title[i])
        ox,oy=([14,23],[-.4,2.1]) if i<3 else ([-.4,2.1],[17,-4])
        ax.set(xlim=ox,ylim=oy,xlabel="Observed $r$ (mag)" if i<3 else "$(g-r)_0$ (mag)",
               ylabel="$(g-r)_0$ (mag)" if i<3 else "$M_g$ (mag)")
        if i<3:
            for r in (20,21,22):
                line(ax,r,True,color="#e7e7e7",zorder=5)
            ax.set_xticks([14,16,18,20,21,22,23])
        else:
            ax.scatter(t["low_luminosity_colour"],t["low_luminosity_Mg"],s=10,facecolor="none",edgecolor="black",
                       lw=.45,label="47 Gaia sources",zorder=7)
            ax.legend(loc="lower right",bbox_to_anchor=(.99,.21),frameon=True,edgecolor="white")
        letter(ax,chr(97+i))
        weights=t["support_weight"] if i==1 else w
        counts=t[nkey]
        r=h_audit(title[i],(x[1:]+x[:-1])/2,(y[1:]+y[:-1])/2,counts,weights,ox,oy)
        if i in (0,1):
            sample=records(cache/"coverage/probability_sample.csv")
            n="n" if i==0 else "with_pdf"
            r.update(N_complete=sum(int(a[n]) for a in sample),weight_complete=sum(float(a["weight"])*int(a[n]) for a in sample))
        if i==2:
            r["N_complete"]=int(t["roster_reference_n"])
        if i==3:
            r.update(N_complete=int(t["train_n"]),weight_complete=weights.sum()+float(t["train_outside_weight"]))
        rows.append({**r,**exact.get(title[i],{}),**sat(value,norm)})
    save(fig,out,"Fig01_information_domain",t,rows)


def distance(cache,analysis,out):
    t=read(cache/"references/matched_figure_inputs.npz")
    scales=json.loads((REPO/"manifests/unified_sample_20261127/training/scales.json").read_text())["offset_mu"]
    fig=figure(88)
    limits=(((-1.45,.40),(-1.45,1.30),(-1.6,1.6)),((-1.20,2.),(-1.20,1.70),(-6.,2.)),((-.70,2.),(-.70,1.70),(-6.,2.)))
    names=(("gaia","Gaia geometry","gaia_geometry_quality"),("specdis","SpecDis","specdis_qualified"),("spdist","SPDist","spdist_qualified"))
    weights=1/t["probability"]
    cells={}
    hs=[]
    for (name,_,flag),(xx,yy,zz) in zip(names,limits):
        mu=t[name+"_mu"]+scales[name]
        x=(mu-10)/5
        y=(t["qrf"][:,2]-10)/5
        d=t["qrf"][:,2]-mu
        j=t[flag]&np.isfinite(x)&np.isfinite(y)
        same=j&np.isfinite(t["simple"][:,2])&np.isfinite(t["bj"][:,2])
        xedges,yedges,dedges=steps(*xx,.025),steps(*yy,.025),steps(*zz,.05)
        h1=hist(x[j],y[j],xedges,yedges,weights[j])
        h2=hist(x[j],d[j],xedges,dedges,weights[j])
        hs.extend([h1,h2])
        cells[name]=(x,y,d,j,same,mu,xedges,yedges,dedges,h1,h2)
    norm=logc(hs)
    data={}
    rows=[]
    for j,((name,title,_),(xx,yy,zz)) in enumerate(zip(names,limits)):
        a=[15,67,119][j]
        p=ax_mm(fig,a,28.2,45,43.)
        q=ax_mm(fig,a,15,45,12,sharex=p)
        x,y,d,good,same,mu,xe,ye,de,h1,h2=cells[name]
        im=density(p,xe,ye,h1,norm)
        density(q,xe,de,h2,norm)
        p.plot(xx,xx,color=GREY,ls="--",lw=.7,zorder=4)
        line(q)
        p.set(title=title,xlim=xx,ylim=yy)
        q.set(ylim=zz,xlabel=r"$\log_{10}(d_{\rm ref}/{\rm kpc})$")
        p.tick_params(labelbottom=False)
        p.yaxis.set_major_locator(ticker.MaxNLocator(5))
        q.yaxis.set_major_locator(ticker.MaxNLocator(3))
        q.xaxis.set_major_locator(ticker.MaxNLocator(4))
        if j==0:
            p.set_ylabel(r"$\log_{10}(d_{\rm Photdis}/{\rm kpc})$")
            q.set_ylabel(r"$\Delta\mu$ (mag)")
        letter(p,chr(97+j))
        letter(q,chr(100+j))
        for key,value in zip(("xe","ye","de","main_weight","residual_weight"),(xe,ye,de,h1,h2)):
            data[f"{name}_{key}"]=value
        for key,label,color,ls in METHOD:
            a1=profile(x[same],(t[key][:,2]-mu)[same],steps(-2,2,.25),weights[same],24,20,
                       t["sky_block"][same] if key=="qrf" else None)
            data[f"{name}_{key}_trend"]=a1
            xx1,v=a1[:,0],a1[:,2]
            ok=(v>=zz[0])&(v<=zz[1])
            main_v=xx1+v/5
            p.plot(xx1,np.where((main_v>=yy[0])&(main_v<=yy[1]),main_v,np.nan),lw=1.05,
                   marker=".",ms=2.6,ls=ls,color=color,zorder=6)
            q.plot(xx1,np.where(ok,v,np.nan),lw=1.05,marker=".",ms=2.6,ls=ls,color=color,zorder=7)
            if key=="qrf":
                q.fill_between(xx1,a1[:,6],a1[:,7],where=ok,color=RED,alpha=.25,lw=0,zorder=4)
            for x0,off in zip(xx1[~ok],v[~ok]):
                if not xx[0]<=x0<=xx[1]:
                    continue
                level=zz[1] if off>zz[1] else zz[0]
                yp=level-(1 if off>zz[1] else -1)*.36*(zz[1]-zz[0])
                q.annotate("",(x0,level),(x0,yp),arrowprops={"arrowstyle":"-|>","lw":.75,"color":color},zorder=10)
                if key=="qrf" or name!="gaia":
                    right = x0 > xx[0]+.69*(xx[1]-xx[0])
                    q.annotate(f"{off:+.2f} mag",(x0,yp),xytext=(-3 if right else 3,1),ha="right" if right else "left",
                        textcoords="offset points",fontsize=7,color=color,
                        bbox={"facecolor":"white","edgecolor":"none","pad":.3,"alpha":.85},zorder=12)
        rows.extend([dict(reference=name,cohort_common=int(same.sum()),cohort_qrf=int(good.sum()),
            **audit(f"{name}_main",x[good],y[good],xx,yy,weights[good]),**sat(h1,norm)),
            dict(reference=name,cohort_common=int(same.sum()),cohort_qrf=int(good.sum()),
            **audit(f"{name}_residual",x[good],d[good],xx,zz,weights[good]),**sat(h2,norm))])
    bar(fig,im,165.2,15,56.2,"Weighted count per bin","max")
    fig.legend([Line2D([],[],color=c,ls=ls,lw=1.1) for _,_,c,ls in METHOD],[d[1] for d in METHOD],
               ncol=3,loc="upper center",bbox_to_anchor=(.5,.995),frameon=False)
    save(fig,out,"Fig02_same_star_distances",data,rows)


def conditional(cache,analysis,out):
    t=read(cache/"references/matched_figure_inputs.npz")
    mu=t["specdis_mu"]+json.loads((REPO/"manifests/unified_sample_20261127/training/scales.json").read_text())["offset_mu"]["specdis"]
    mask=t["specdis_qualified"]&np.isfinite(mu)&np.isfinite(t["qrf"][:,2])
    x=t["common_observed_r"][mask]
    y=(t["common_mag0"][:,0]-t["common_mag0"][:,1])[mask]
    q=t["qrf"][mask]
    mu=mu[mask]
    w=1/t["probability"][mask]
    block=t["sky_block"][mask]
    d=q[:,2]-mu
    rel=10**(d/5)-1
    present=(q[:,1]<=mu)&(mu<=q[:,3])
    width=q[:,3]-q[:,1]
    rows=[]
    def cell(x0,x1,y0,y1):
        j=(x>=x0)&(x<x1)&(y>=y0)&(y<y1)
        n,ne,nb=j.sum(),ess(w[j]),len(np.unique(block[j]))
        good=n>=30 and ne>=20 and nb>=5
        v=np.full(5,np.nan)
        if good:
            v=np.array([wq([.5],d[j],w[j])[0],100*1.4826*wq([.5],abs(rel[j]-wq([.5],rel[j],w[j])[0]),w[j])[0],
                100*np.average(abs(d[j])>1,weights=w[j]),np.average(present[j],weights=w[j]),wq([.5],width[j],w[j])[0]])
        return [x0,x1,y0,y1,int(n),ne,nb,*v]
    for i in steps(14,22.5,.5):
        for j in steps(-.4,1.7,.1):
            main=cell(i,i+.5,j,j+.1)
            kids=[cell(a,a+.25,b,b+.05) for a in (i,i+.25) for b in (j,j+.05)] if main[4]>=120 else []
            rows.extend(kids if kids and all(np.isfinite(k[7]) for k in kids) else [main])
    table=np.asarray(rows)
    limits=[[-.4,.4],[0,60],[0,40],[0,1],[0,3]]
    ticks=[.1,10.,10.,1.,.5]
    for i,(lo,hi) in enumerate(limits):
        values=table[np.isfinite(table[:,7+i]),7+i]
        frac=np.mean((values<lo)|(values>hi))
        if frac>.05 and i!=3:
            if i==0:
                extent=np.ceil(np.quantile(abs(values),.96)/ticks[i])*ticks[i]
                limits[i]=[-extent,extent]
            else:
                limits[i][1]=max(hi,np.ceil(np.quantile(values,.96)/ticks[i])*ticks[i])
    fig=figure(106)
    titles=("Median modulus bias","Relative-distance NMAD","Severe errors","Reference-centre containment","Median 68% interval (mag)")
    labels=("mag","%","%","Fraction",None)
    summaries=[dict(**audit("SpecDis_all",x,y,[14,23],[-.4,1.8],w),references_r21_22=int(((x>=21)&(x<22)).sum()),
                    references_r22_23=int(((x>=22)&(x<23)).sum()))]
    data={"grid":table,"limits":np.array(limits)}
    for i,(title,label,(lo,hi)) in enumerate(zip(titles,labels,limits)):
        a=[13,70,127][i%3]
        b=[64,14][i//3]
        ax=ax_mm(fig,a,b,40,30)
        cm=plt.get_cmap("RdBu_r" if i==0 else "viridis")
        norm=TwoSlopeNorm(0,lo,hi) if i==0 else Normalize(lo,hi)
        val=table[:,7+i]
        for r,v in zip(table,val):
            x0,x1,y0,y1,n,_,_=r[:7]
            if n:
                ax.add_patch(Rectangle((x0,y0),x1-x0,y1-y0,facecolor=cm(norm(v)) if np.isfinite(v) else "#e5e5e5",lw=0,rasterized=True))
        low=np.any(val<lo); high=np.any(val>hi)
        cb=bar(fig,plt.cm.ScalarMappable(norm,cm),a+41.2,b,30,label,"both" if low and high else "max" if high else "min" if low else "neither")
        cb.locator=ticker.MaxNLocator(4); cb.update_ticks()
        ax.set(xlim=(14,23),ylim=(-.4,1.8),title=title,xticks=[14,17,20,23],yticks=[0,.5,1,1.5])
        ax.set_xlabel("Observed $r$ (mag)")
        if i%3==0:
            ax.set_ylabel("$(g-r)_0$ (mag)")
        else:
            ax.tick_params(labelleft=False)
        letter(ax,chr(97+i))
        summaries.append(dict(panel=title,valid_cells=int(np.isfinite(val).sum()),thin_cells=int(((table[:,4]>0)&~np.isfinite(val)).sum()),
            lower=lo,upper=hi,saturated=int(((val<lo)|(val>hi)).sum())))
    ax=ax_mm(fig,127,14,40,30)
    rows_pit=records(cache/"references/pit_histograms.csv")
    for lo,c,expected in zip((20,21,22),(BLUE,TEAL,ORANGE),(5694,2889,90)):
        j=[r for r in rows_pit if r["metric"]=="signed_parallax_predictive_PIT" and r["design"]=="reference_ipw" and float(r["r_lo"])==lo]
        assert int(j[0]["n"])==expected and len(j)==10
        pp=np.array([float(r["weight"]) for r in j])
        data[f"PIT_{lo}"]=pp
        ax.stairs(pp/pp.sum()*10,np.linspace(0,1,11),color=c,label=f"{lo}–{lo+1} ({expected:,})")
    ax.set(xlim=(0,1),ylim=(0,1.8),ylabel="Density",title="Signed-parallax PIT",xlabel="Predictive PIT")
    line(ax,1)
    letter(ax,"f")
    ax.legend(frameon=False,ncol=1,loc="lower center",bbox_to_anchor=(.52,0),fontsize=7.2)
    save(fig,out,"Fig03_conditional_errors",data,summaries)
    write(out/"Fig03_adaptive_grid.csv",[dict(zip(("r0","r1","gr0","gr1","n","ess","blocks","bias","nmad_pct","tail_pct","containment","width"),r)) for r in rows])


def contour_mass(ax,x,y,dx,dy,color="black",smooth=1,ls="-"):
    if len(x)<20:
        return np.nan, np.empty((0,0))
    xe=np.arange(np.floor(x.min()/dx)*dx-dx,np.ceil(x.max()/dx)*dx+2*dx,dx)
    ye=np.arange(np.floor(y.min()/dy)*dy-dy,np.ceil(y.max()/dy)*dy+2*dy,dy)
    if len(xe)*len(ye)>2_000_000:
        raise ValueError("The contour grid exceeds the declared size budget")
    h=hist(x,y,xe,ye).T
    raw=h.copy()
    if smooth:
        h=gaussian_filter(h,smooth)
    ordered=np.sort(h.ravel())[::-1]
    k=np.searchsorted(np.cumsum(ordered),.68*h.sum())
    level=ordered[k]
    if level<h.max():
        ax.contour((xe[:-1]+xe[1:])/2,(ye[:-1]+ye[1:])/2,h,levels=[level],colors=[color],
                   linewidths=.75,linestyles=[ls],zorder=5)
    return h[h>=level].sum()/h.sum(), raw


def cluster_plate(cache,analysis,out,names,continued=False):
    limits=(((.10,.75),(6.8,0),(14.75,21.25),(-5.3,2.3)),
            ((-.4,.70),(7.2,1.6),(16,21.5),(-6.4,3.)),((.05,.60),(6.7,1),(15.75,21.25),(-3.5,3.4)))
    profiles, data, rows, maps = {}, {}, [], []
    t=read(cache/"systems/cluster_figure_inputs.npz")
    for i,name in enumerate(names):
        if continued:
            a=read(analysis/"systems"/f"{name}_figure.npz")
            j=a["qrf_rows"]
            mu=a["mu"][j]
            r=a["common_observed_r"][j]
            m=a["common_mag0"][j]
            q=a["qrf"]
            sigma=float(a["scale_common_sigma"][j][0])
        else:
            j=(t["system"]==name)&~t["in_common_training"]&np.isfinite(t["qrf"][:,2])
            mu=t["mu"][j]
            r=t["common_observed_r"][j]
            m=t["common_mag0"][j]
            q=t["qrf"][j]
            sigma=float(t["scale_common_sigma"][j][0])
        c=m[:,0]-m[:,1]
        Mr=m[:,1]-mu
        delta=q[:,2]-mu
        if continued:
            def extend(x):
                a,b=np.quantile(x,[.005,.995])
                return a-.05*(b-a),b+.05*(b-a)
            cl,ml=extend(c),extend(Mr)[::-1]
            rl=(r.min()-.15,r.max()+.15)
            dl=(np.min(delta)-.15,np.max(delta)+.15)
        else:
            cl,ml,rl,dl=limits[i]
        re=np.arange(rl[0],rl[1]+.08,.08)
        de=np.arange(dl[0],dl[1]+.10,.10)
        h=hist(r,delta,re,de)
        maps.append(h)
        profiles[name]=(c,Mr,r,delta,sigma,cl,ml,rl,dl,re,de,h)
    fig=figure(99)
    norm=logc(maps)
    color=TwoSlopeNorm(0,-1.5,1.5)
    for i,name in enumerate(names):
        a=[15,67,119][i] if len(names)==3 else [17,100][i] if len(names)==2 else 43
        width=43 if len(names)==3 else 58 if len(names)==2 else 91
        p=ax_mm(fig,a,47,width,43)
        q=ax_mm(fig,a,12,width,24)
        c,Mr,r,d,sigma,cl,ml,rl,dl,re,de,h=profiles[name]
        order=np.argsort(r,kind="stable")
        p.scatter(c[order],Mr[order],c=d[order],s=1.5,lw=0,norm=color,cmap="RdBu_r",rasterized=True)
        faint=r>=20
        mass, contour=contour_mass(p,c[faint],Mr[faint],.025,.12,smooth=1.)
        p.set(title=name.replace("_"," "),xlim=cl,ylim=ml,xlabel="$(g-r)_0$ (mag)")
        density(q,re,de,h,norm)
        q.set(xlim=rl,ylim=dl,xlabel="Observed $r$ (mag)")
        q.yaxis.set_major_locator(ticker.MaxNLocator(4))
        q.axhspan(-sigma,sigma,color="#444444",alpha=.21,lw=0,zorder=2)
        line(q)
        line(q,20,True)
        trend=[]
        rng=np.random.default_rng(20261129+i)
        bins=steps(np.floor(min(r)*4)/4,23,.25)
        for lo,hi in zip(bins[:-1],bins[1:]):
            j=(r>=lo)&(r<hi)
            if j.sum()<20:
                continue
            qq=np.quantile(d[j],Q)
            boots=np.median(rng.choice(d[j],(384,j.sum()),replace=True),axis=1)
            trend.append([(lo+hi)/2,*qq,*np.quantile(boots,[.025,.975]),j.sum()])
        tr=np.asarray(trend).reshape(-1,7)
        if len(tr):
            q.fill_between(tr[:,0],tr[:,1],tr[:,3],color=ORANGE,alpha=.20,lw=0,zorder=4)
            q.plot(tr[:,0],tr[:,2],"-",color=RED,lw=1,zorder=5)
            q.errorbar(tr[:,0],tr[:,2],yerr=np.maximum(0,[tr[:,2]-tr[:,4],tr[:,5]-tr[:,2]]),
                       lw=.55,color=RED,fmt=".",ms=2.5,capsize=1.2,zorder=6)
        if i==0:
            p.set_ylabel(r"$M_r$ (mag)")
            q.set_ylabel(r"$\Delta\mu$ (mag)")
        letter(p,chr(97+i))
        letter(q,chr(97+len(names)+i))
        data.update({name+"_density":h,name+"_r_edges":re,name+"_residual_edges":de,name+"_trend":tr,
                     name+"_CMD":np.column_stack((c,Mr,d,r)),name+"_contour":contour,name+"_type":np.repeat(b"PSF",len(r))})
        rows.extend([dict(**audit(name+"_CMD",c,Mr,cl,ml),n_faint=int(faint.sum()),contour_mass=mass,
                     saturated_weight=int((abs(d)>1.5).sum())),dict(**audit(name+"_residual",r,d,rl,dl),
                     scale_sigma=sigma,**sat(h,norm))])
    a=[15,67,119][len(names)-1] if len(names)==3 else [17,100][len(names)-1] if len(names)==2 else 43
    loc=a+width+1.2
    bar(fig,plt.cm.ScalarMappable(color,"RdBu_r"),loc,47,43,r"$\Delta\mu$ (mag)","both")
    bar(fig,plt.cm.ScalarMappable(norm,"viridis"),loc,12,24,"Count","max")
    suffix="_continued" if continued else ""
    save(fig,out,f"Fig04_cluster_sequences{suffix}",data,rows)


def clusters(cache,analysis,out):
    cluster_plate(cache,analysis,out,("NGC_6362","M13","M92"))
    p=analysis/"systems/anchor_selection.json"
    if p.is_file():
        names=json.loads(p.read_text())["chosen"]
        if names:
            cluster_plate(cache,analysis,out,names,True)


def migration(cache,analysis,out):
    p=analysis/"population"
    t=read(p/"migration_conditionals.npz")
    lf=records(p/"weighted_luminosity.csv")
    support=records(p/"reference_layer_support.csv")
    m=t["specdis_empirical_forward"][3]
    fig=figure(122)
    data={}
    rows=[]
    labels=("<0.5","0.5–1","1–2","2–5","5–10","10–20","20–50","50+")
    ntick=np.arange(8)+.5
    titles=(("Ordinary dwarfs","dwarf",0),("Metal-poor dwarfs","metal_poor_dwarf",1),
            ("Intermediate gravity","intermediate",4),("Giants","giant",3))
    for i,(title,group,k) in enumerate(titles):
        l=[19,72][i%2]
        b=[68,15][i//2]
        ax=ax_mm(fig,l,b,39,37)
        val=m[k]
        z=density(ax,np.arange(9),np.arange(10),val,Normalize(0,1),positive=False)
        relevant=[r for r in support if r["reference"]=="specdis" and r["scenario"]=="empirical" and
                  r["population"]==group and r["assignment"]=="integrated"]
        assert len(relevant)==8
        for j,r in enumerate(relevant):
            if not np.isfinite(val[j]).any():
                ax.add_patch(Rectangle((j,0),1,9,color="#e5e5e5",lw=0,zorder=2))
            elif float(r["ess"])<10:
                ax.add_patch(Rectangle((j,0),1,9,facecolor="none",edgecolor="#dedede",hatch="///",lw=0,zorder=3))
        ax.set(xticks=ntick,xticklabels=labels,yticks=np.arange(9)+.5,yticklabels=(*labels,"No PDF"),
               xlim=(0,8),ylim=(0,9),title=title)
        ax.tick_params(axis="x",labelrotation=55,labelsize=7)
        ax.tick_params(axis="y",labelsize=7)
        if i<2: ax.tick_params(labelbottom=False)
        if i%2: ax.tick_params(labelleft=False)
        if i>=2: ax.set_xlabel("Reference layer (kpc)")
        if i%2==0: ax.set_ylabel("Assigned layer (kpc)")
        letter(ax,chr(97+i))
        rows.append(dict(panel=title,columns=8,empty_columns=int((~np.isfinite(val).any(axis=1)).sum()),
              columns_ess_below_10=sum(float(r["ess"])<10 for r in relevant),assigned_no_pdf_mass=t["specdis_empirical"][3,k,:,-1].sum()))
    bar(fig,z,112.2,19,82,"Assignment probability")
    l=ax_mm(fig,132,68,42,37)
    a=ax_mm(fig,132,15,42,37)
    lr=[]
    for scenario,label,col in SCENARIO:
        sub=[r for r in lf if r["reference"]=="specdis" and r["scenario"]==scenario and r["population"]=="giant"]
        edge=np.array([float(r["mr_low"]) for r in sub]+[float(sub[-1]["mr_high"])])
        h=np.array([float(r["fraction"]) for r in sub])
        cum=np.r_[0.,np.cumsum(h)]
        qr=np.interp([.005,.995],cum,edge)
        lr.append(qr)
        l.stairs(h,edge,color=col,lw=1.1,label=label)
        data[scenario+"_giant"]=h
        for reference,ls in (("specdis","-"),("spdist","--")):
            f=t[reference+"_"+scenario+"_distance_cdf"]
            data[reference+"_"+scenario+"_cdf"]=f
            a.plot(f[:,0],f[:,1],color=col,ls=ls,lw=1.1)
            if scenario=="empirical":
                a.fill_between(f[:,0],f[:,2],f[:,3],color="#aaaaaa",alpha=.25,lw=0)
    low=np.floor(np.min(lr)*2)/2
    high=np.ceil(np.max(lr)*2)/2
    l.set(xlim=(low,high),xlabel="$M_r$ (mag)",ylabel="Probability per 0.5 mag")
    l.set_title("Weighted reference\nluminosity distribution",pad=2)
    l.legend(frameon=False,loc="upper right",fontsize=7)
    letter(l,"e",(0.,1.15))
    a.set(xscale="log",xlim=(.2,100),ylim=(0,1),ylabel="Cumulative probability",xlabel="Reference distance (kpc)")
    a.set_title("Assigned 5–10 kpc")
    a.axvspan(5,10,color="#e9e9e9",zorder=0)
    line(a,5,True)
    line(a,10,True)
    a.set_xticks([.2,1,5,10,100],labels=["0.2","1","5","10","100"])
    a.legend([Line2D([],[],color=GREY,ls=ls) for ls in ("-","--")],["SpecDis","SPDist"],
             loc="lower right",frameon=False,fontsize=7)
    letter(a,"f",(0.,1.1))
    data.update(matrix=m,luminosity_edges=edge,luminosity_range=np.array([low,high]))
    for scenario,_,_ in SCENARIO:
        h=data[scenario+"_giant"]
        display=(edge[:-1]>=low)&(edge[1:]<=high)
        rows.append(dict(panel="LF",scenario=scenario,M_r_low=low,M_r_high=high,total_probability=1.,
                         displayed_probability=h[display].sum(),out_of_view_probability=1-h[display].sum()))
        for reference in ("specdis","spdist"):
            f=data[reference+"_"+scenario+"_cdf"]
            rows.append(dict(panel="CDF",scenario=scenario,reference=reference,calculated_min=f[0,0],calculated_max=f[-1,0],
                 f_5=f[np.searchsorted(f[:,0],5),1],f_10=f[np.searchsorted(f[:,0],10),1],
                 visual_outside_probability=np.interp(.2,f[:,0],f[:,1])+1-np.interp(100,f[:,0],f[:,1])))
    save(fig,out,"Fig05_population_migration",data,rows)


def deep(cache,analysis,out):
    names=("ELAIS-N1","E-COSMOS")
    phases=(("Stellar label",1,BLUE,"-"),("Compact, other template",2,ORANGE,"-"),
            ("Extended",3,TEAL,"-"),("Unknown",0,GREY,"--"))
    t={}
    all_colors, all_trends=[],[]
    rr=steps(18.5,23,.075)
    yy=steps(-4.5,4.5,.15)
    for field,scale in zip(names,((.71,.55,.86),(1.18,.90,1.43))):
        a=read(cache/"deep"/f"{field}_figure_inputs.npz")
        raw=read(cache/"deep/raw"/field/"matched.npz")
        np.testing.assert_array_equal(raw["common_observed_r"],a["r"])
        assert np.all(raw["TYPE"]==b"PSF")
        band=raw["bands"].tolist()
        ix=[band.index(k) for k in ("HSC-G","HSC-I","MegaCam-u")]
        f=raw["deep_flux_microjy"][:,ix]
        qa=raw["deep_quality"][:,ix]&(f>0)
        with np.errstate(divide="ignore",invalid="ignore"):
            g,i,u=np.where(qa,-2.5*np.log10(f),np.nan).T
        xy=np.column_stack((g-i,u-g))
        np.testing.assert_allclose(xy[:,1],a["extra_colours"][:,0],atol=1.e-12,equal_nan=True)
        col=(a["r"]>=20)&(a["r"]<23)&np.isfinite(xy).all(axis=1)
        all_colors.append(xy[col])
        residual=a["standardized"][:,0]
        h=hist(a["r"],residual,rr,yy)
        lev=a["qrf_mu"][None,:]-a["prior_summaries"][:,0]
        common=np.isfinite(lev).all(axis=0)&a["support"]&~a["selection"]
        trends=[profile(a["ext_r"][common],v[common],steps(18.5,23,.5),n=25) for v in lev]
        # A 0.5-mag-wide trend combines identical source sets for every population scenario.
        b=trends[0][:,2]
        all_trends.extend([j[:,2] for j in trends]+[b-scale[1],b-scale[2]])
        t[field]=(a,xy,col,residual,h,common,trends,lev,scale)
    color_quant=np.quantile(np.concatenate(all_colors),[.005,.995],axis=0)
    xx=[0.,2.8]; zz=[-.4,3.1]
    for j,v in enumerate((xx,zz)):
        if color_quant[0,j]<v[0]: v[0]=np.floor(color_quant[0,j]*10)/10-.05
        if color_quant[1,j]>v[1]: v[1]=np.ceil(color_quant[1,j]*10)/10+.05
    pools=np.concatenate(all_trends)
    dist=[-.6,2.7]
    if pools.min()<dist[0]: dist[0]=np.floor(pools.min()*5)/5-.1
    if pools.max()>dist[1]: dist[1]=np.ceil(pools.max()*5)/5+.1
    de=np.arange(dist[0],dist[1]+.05,.05)
    h2={k:hist(v[0]["ext_r"][v[5]],v[7][0,v[5]],rr,de) for k,v in t.items()}
    norm=logc([v[4] for v in t.values()])
    norm2=logc(list(h2.values()))
    fig=figure(130)
    rows,d={},[]
    for j,field in enumerate(names):
        a,xy,col,residual,h,common,trends,lev,scale=t[field]
        left=[16,97][j]
        p=ax_mm(fig,left,102,67,18)
        q=ax_mm(fig,left,55,67,34)
        s=ax_mm(fig,left,12,67,28)
        im=density(p,rr,yy,h,norm)
        p.axhspan(-1,1,color="#adadad",alpha=.24,lw=0)
        line(p)
        phot=profile(a["r"],residual,steps(18.5,23,.25),n=25)
        p.plot(phot[:,0],phot[:,2],color=RED,lw=1.1,zorder=5)
        p.set(title=field,xlim=(18.5,23),ylim=(-4.5,4.5),yticks=[-4,0,4])
        p.tick_params(labelbottom=False)
        letter(p,chr(97+j))
        for label,k,c,ls in phases:
            take=col&(a["global_label"]==k)
            frac,histogram=contour_mass(q,*xy[take].T,.04,.05,color=c,ls=ls)
            rows[f"{field}_population_{k}"]=histogram
            d.append(dict(**audit(f"{field}_{label}",*xy[take].T,xx,zz),contour_mass=frac,
                total_category=int(((a["r"]>=20)&(a["r"]<23)&(a["global_label"]==k)).sum()),
                u_band="MegaCam-u; uS not substituted"))
        q.set(xlim=xx,ylim=zz,xlabel=r"$(g_{\rm HSC}-i_{\rm HSC})_{\rm obs}$ (mag)")
        letter(q,chr(99+j))
        im2=density(s,rr,de,h2[field],norm2)
        line(s)
        for tr,colr in zip(trends,("#222222",BLUE,ORANGE)):
            s.plot(tr[:,0],tr[:,2],color=colr,lw=1.05)
        tr=trends[0]
        s.fill_between(tr[:,0],tr[:,2]-scale[2],tr[:,2]-scale[1],color=PURPLE,alpha=.16,lw=0,zorder=4)
        s.plot(tr[:,0],tr[:,2]-scale[0],ls="-" if j==0 else "--",color=PURPLE,lw=1.05,zorder=5)
        s.set(xlim=(18.5,23),ylim=dist,xlabel="Observed $r$ (mag)")
        letter(s,chr(101+j))
        if j==0:
            p.set_ylabel(r"$g$ residual / $\sigma$")
            q.set_ylabel(r"$(u_{\rm CLAUDS}-g_{\rm HSC})_{\rm obs}$ (mag)")
            s.set_ylabel(r"$\mu_{\rm Photdis}-\mu_{\rm HSC}$ (mag)")
        d.extend([dict(**audit(field+"_photometry",a["r"],residual,[18.5,23],[-4.5,4.5]),**sat(h,norm)),
            dict(**audit(field+"_distance",a["ext_r"][common],lev[0,common],[18.5,23],dist),**sat(h2[field],norm2))])
        rows.update({field+"_photo":h,field+"_distance":h2[field],field+"_photo_trend":phot,
                     field+"_distance_trends":np.stack(trends),field+"_scale":np.asarray(scale)})
    for cb,floor,high in ((bar(fig,im,165.2,102,18,"Pairs/bin","max"),1,norm.vmax),
                          (bar(fig,im2,165.2,12,28,"Pairs/bin","max"),1,norm2.vmax)):
        cb.set_ticks([v for v in (floor,3,10,30,100) if v<=high])
        cb.ax.yaxis.set_major_formatter(ticker.FormatStrFormatter("%d"))
        cb.ax.yaxis.set_minor_formatter(ticker.NullFormatter())
    fig.legend([Line2D([],[],color=c,ls=ls) for _,_,c,ls in phases],[p[0] for p in phases],loc="center",
               bbox_to_anchor=(.49,.735),frameon=False,ncol=4,columnspacing=.9)
    fig.legend([Line2D([],[],color=c,ls=ls) for c,ls in (("#222222","-"),(BLUE,"-"),(ORANGE,"-"),(PURPLE,"-"),(PURPLE,"--"))],
              ["Original","Disk-rich","Halo-rich","EN1 shift","COS candidate"],loc="center",bbox_to_anchor=(.50,.337),
              frameon=False,ncol=5,columnspacing=.95)
    rows.update(r_edges=rr,photo_residual_edges=yy,distance_residual_edges=de,colour_limits=np.array([xx,zz]))
    save(fig,out,"Fig06_deep_field_constraints",rows,d)


def stream(cache,analysis,out):
    t=read(analysis/"systems/gd1_five_degree.npz")
    fig=figure(90)
    positive=np.concatenate([v[v>0] for v in (t["thin_density"],t["cocoon_density"])])
    vmax=.65
    if np.mean(positive>vmax)>.02:
        vmax=np.ceil(np.quantile(positive,.995)/.05)*.05
    norm=Normalize(0,vmax)
    for j,(tag,title) in enumerate((("thin","Thin stream"),("cocoon","Cocoon"))):
        left=[16,98][j]
        p=ax_mm(fig,left,47,65,30)
        a=ax_mm(fig,left,11,65,24)
        p.axhspan(5*np.log10(.9),5*np.log10(1.1),color="#f2f2f2",zorder=0)
        m=density(p,t["phi_edges"],t["delta_edges"],t[tag+"_density"],norm)
        line(p)
        for v in (5*np.log10(.9),5*np.log10(1.1)):
            line(p,v,color="#eeeeee",ls=":",lw=.85)
        p.set(ylim=(-3.2,3.2),xlim=(-40,-10),title=title,xlabel=r"$\phi_1$ (deg)",xticks=t["phi_edges"])
        a.plot(t["window"]*100,t[tag+"_hard"],color=BLUE,ls="--",label="Distance median")
        a.plot(t["window"]*100,t[tag+"_soft"],color=RED,label="Integrated PDF")
        a.set(xscale="log",xlim=(2,80),ylim=(0,1),xlabel="Relative half-window (%)")
        a.set_xticks([2,5,10,20,50,80],labels=["2","5","10","20","50","80"])
        a.xaxis.set_minor_locator(ticker.NullLocator())
        line(a,10,True)
        if j==0:
            p.set_ylabel(r"$\Delta\mu$ from track (mag)")
            a.set_ylabel("Recovered fraction")
        else:
            a.tick_params(labelleft=False)
        letter(p,chr(97+j))
        letter(a,chr(99+j))
    bar(fig,m,164.2,47,30,r"PDF density (mag$^{-1}$)",
        "max" if np.any(positive>vmax) else "neither")
    fig.legend([Line2D([],[],color=BLUE,ls="--"),Line2D([],[],color=RED)],["Distance median","Integrated PDF"],
               loc="center",bbox_to_anchor=(.5,.958),frameon=False,ncol=2)
    rows=records(analysis/"systems/gd1_five_degree_audit.csv")
    for name in ("thin","cocoon"):
        rows.append(dict(panel=name,**sat(t[name+"_density"],norm)))
    save(fig,out,"Fig07_gd1_full_pdf",dict(**t,vmax=vmax),rows)


def sky(cache,analysis,out):
    t=read(cache/"figures/FigA1_sky_footprint.npz")
    fig=figure(98)
    norm=LogNorm(1,3e4)
    rows=[]
    for j,(title,v) in enumerate(zip(("All PSF point sources","Within 2 kpc","2–5 kpc","5–10 kpc"),t["counts"])):
        a=[8,91][j%2]
        b=[51,9][j//2]
        ax=ax_mm(fig,a,b,73,36,projection="aitoff")
        w=np.divide(v,t["area"],out=np.zeros_like(v),where=t["area"]>0)
        im=ax.pcolormesh(-np.deg2rad(t["lon"]),np.deg2rad(t["lat"]),np.ma.masked_less_equal(w[t["pixel"]],0),
                          shading="flat",cmap="viridis",norm=norm,rasterized=True)
        ax.set_longitude_grid(60)
        ax.set_latitude_grid(30)
        ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda theta,_:f"{-round(np.rad2deg(theta))}°"))
        ax.tick_params(labelsize=7.5)
        ax.set_title(title,pad=7)
        ax.grid(color="#9c9c9c",alpha=.38,lw=.33)
        letter(ax,chr(97+j),(0,.99))
        rows.append(dict(panel=title,total_weight=v.sum(),mapped_weight=v[t["area"]>0].sum(),
            weight_on_zero_area=v[t["area"]<=0].sum(),area_deg2=t["area"].sum(),pixels_zero_area=int((t["area"]<=0).sum()),
            covered_pixels_zero_value=int(((t["area"]>0)&(v==0)).sum()),pixels_saturated=int((w>3e4).sum())))
    bar(fig,im,165.2,10,77,r"Source-equivalent surface density (deg$^{-2}$)","max")
    save(fig,out,"FigA1_sky_footprint",t,rows)


def seam(cache,analysis,out):
    t=read(cache/"seam/seam_figure_inputs.npz")
    fig=figure(102)
    limits=((-0.4,.4),(-.25,.25),(-.25,.35),(-.55,.4),(-.4,.3),(-1.2,1.2))
    ds=-t["phot_delta"]
    ys=[*ds.T,ds[:,0]-ds[:,1],ds[:,1]-ds[:,2]]
    cells={}
    for j,v in enumerate(ys):
        x=t["phot_r"] if j<3 else t["phot_colour"]
        xr=(16,23) if j<3 else (-.25,2.1)
        h=hist(x,v,steps(*xr,.05 if j<3 else .025),steps(*limits[j],.005))
        cells[j]=(x,v,xr,h)
    norm=logc([x[3] for x in cells.values()])
    rows,fields=[],{}
    for j,title in enumerate(("$g$ band","$r$ band","$z$ band","$(g-r)_0$","$(r-z)_0$","Distance modulus")):
        x1=[15,67,119][j%3]
        b=[59,13][j//3]
        ax=ax_mm(fig,x1,b,44,31)
        lim=limits[j]
        if j<5:
            x,v,xr,h=cells[j]
            xe,ye=steps(*xr,.05 if j<3 else .025),steps(*lim,.005)
            im=density(ax,xe,ye,h,norm)
            trend=profile(x,v,steps(16,23,.5) if j<3 else np.arange(-.3,2.21,.1),n=20)
            ax.fill_between(trend[:,0],trend[:,1],trend[:,3],color=RED,alpha=.20,lw=0,zorder=3)
            ax.plot(trend[:,0],trend[:,2],color=RED,lw=1.05,zorder=4)
            fields.update({f"panel_{j}_density":h,f"panel_{j}_xedges":xe,f"panel_{j}_yedges":ye,f"panel_{j}_trend":trend})
            rows.append(dict(**audit(title,x,v,xr,lim),**sat(h,norm)))
        else:
            xr=(16,23)
            x,v=t["r"],t["delta"]
            order=np.argsort(x)
            ax.scatter(x[order],v[order],s=1.7,c="#909090",lw=0,alpha=.25,rasterized=True)
            for k,c in zip(np.unique(t["block"]),(BLUE,TEAL)):
                take=t["block"]==k
                tr=profile(x[take],v[take],np.array([16,18,20,21,22,23]),n=10)
                ax.plot(tr[:,0],tr[:,2],color=c,label=f"Block {k}",marker=".",ms=3.,lw=1.05)
                fields["block_"+str(k)]=tr
            ax.legend(frameon=True,edgecolor="white",loc="upper right",fontsize=7,framealpha=.9)
            sel=(x>=22)&(x<23)
            med=np.median(v[sel])
            rows.append(dict(**audit(title,x,v,xr,lim),faint_n=int(sel.sum()),faint_median=med,
                             faint_nmad=1.4826*np.median(np.abs(v[sel]-med))))
        line(ax)
        ax.set(xlim=xr,ylim=lim,title=title,xlabel="South observed $r$ (mag)" if j<3 or j==5 else "South $(g-r)_0$ (mag)")
        ax.yaxis.set_major_locator(ticker.MaxNLocator(4))
        if j in (0,3): ax.set_ylabel("North − South (mag)")
        letter(ax,chr(97+j))
    bar(fig,im,164.2,55,35,"Pairs per bin","max")
    save(fig,out,"FigA2_photometric_seam",fields,rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--analysis",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("figures",nargs="*",default=[])
    args=parser.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    plates=dict(zip(("1","2","3","4","5","6","7","A1","A2"),
                    (information,distance,conditional,clusters,migration,deep,stream,sky,seam)))
    for name in args.figures or plates:
        plates[name](args.cache,args.analysis,args.output)
        print(f"Rendered Figure {name}",flush=True)


if __name__=="__main__":
    main()
