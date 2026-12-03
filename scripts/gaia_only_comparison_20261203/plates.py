"""Render the three scientific plates from compact, tabulated results."""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator,LogLocator
from photdis_advisor_figures import FIG_STYLE,save
from photdis_figure_style import BLUE,GREEN,ORANGE
from photdis_closeout_common import sha

STYLE={'Gaia-C10':('.4',':'),'Gaia-CM10':(BLUE,'-'),'Gaia-CM20':(ORANGE,'--'),'G':(GREEN,'-.'),
       'K_population_G_space':('#7a439b','--'),'K':('#9b4260',':'),'Gaia-Wopt10':('.4','--'),'Gaia-W1CM10':('#7a439b','-')}
DISPLAY={'Gaia-C10':'C10','Gaia-CM10':'CM10','Gaia-CM20':'CM20','K_population_G_space':'K population + G space',
         'Gaia-Wopt10':'W1-selected optical','Gaia-W1CM10':'Optical + W1'}


def legend(fig,names,extra=()):
    handles=[Line2D([],[],lw=1.4,color=STYLE[n][0],ls=STYLE[n][1],label=DISPLAY.get(n,n)) for n in names]
    fig.legend(handles=[*handles,*extra],loc='upper center',frameon=False,ncol=len(handles)+len(extra),fontsize=7.2)


def rect(ax,data,x,y,column,edges,**kwargs):
    xx,yy=edges
    h=np.histogram2d(data[x],data[y],bins=(xx,yy),weights=data[column])[0]
    return ax.pcolormesh(xx,yy,np.ma.masked_less_equal(h.T,0),rasterized=True,**kwargs)


def coverage(tab,out):
    a=pd.read_csv(tab/'cmd_coverage.csv.gz');lf=pd.read_csv(tab/'conditional_luminosity.csv.gz')
    a=a[np.isfinite(a[['g_r_low','r_low','g_r_high','r_high']]).all(axis=1)].copy()
    a['colour']=(a.g_r_low+a.g_r_high)/2;a['r']=(a.r_low+a.r_high)/2
    names=['cmd_parent','gaia10'];titles=['DR11 PSF parent','Gaia ≥10σ · optical S/N >20']
    fig,axes=plt.subplots(2,3,figsize=np.array([180,112])/25.4)
    fig.subplots_adjust(left=.085,right=.9,top=.91,bottom=.175,wspace=.31,hspace=.60)
    meshes=[];xe=np.arange(-.5,2.31,.05);ye=np.arange(12.,23.001,.125)
    for ax,name,title in zip(axes[0],names,titles):
        meshes.append(rect(ax,a[a.layer==name],'colour','r','n',(xe,ye),cmap='Greys',norm=LogNorm(vmin=1)))
        ax.set(xlim=(xe[0],xe[-1]),ylim=(23,12),xlabel=r'$(g-r)_0$ (mag)',title=title)
    axes[0,0].set_ylabel('Observed $r$ (mag)')
    absolute=pd.read_csv(tab/'absolute_cmd.csv.gz')
    absolute=absolute[np.isfinite(absolute.gr_low)&np.isfinite(absolute.gr_high)].copy()
    absolute['gr']=(absolute.gr_low+absolute.gr_high)/2;absolute['Mg']=(absolute.Mg_low+absolute.Mg_high)/2
    ax=axes[0,2];my=np.arange(-3.,16.001,.2)
    meshes.append(rect(ax,absolute[absolute.pool=='gaia10'],'gr','Mg','n',(xe,my),cmap='Greys',norm=LogNorm(vmin=1)))
    def contours(axis,frame,x,y,xedge,yedge):
        h=np.histogram2d(frame[x],frame[y],bins=(xedge,yedge),weights=frame.n)[0]
        sort=np.sort(h.ravel())[::-1];c=np.cumsum(sort)/sort.sum()
        levels=np.unique(sort[np.searchsorted(c,[.9,.5])])
        axis.contour((xedge[:-1]+xedge[1:])/2,(yedge[:-1]+yedge[1:])/2,h.T,
                     levels=np.sort(levels[levels>0]),colors=ORANGE,linewidths=.65)
    contours(axes[0,1],a[a.layer=='gaia20'],'colour','r',xe,ye)
    contours(ax,absolute[absolute.pool=='gaia20'],'gr','Mg',xe,my)
    def counts(layer):
        frame=a[a.layer==layer]
        return np.histogram2d(frame.colour,frame.r,bins=(xe,ye),weights=frame.n)[0]
    denominator=counts('gaia10')
    reliable=np.divide(counts('w1'),denominator,out=np.zeros_like(denominator),where=denominator>0)
    axes[0,1].contour((xe[1:]+xe[:-1])/2,(ye[1:]+ye[:-1])/2,
                      ((denominator>=50)&(reliable>=.5)).astype(float).T,levels=[.5],colors=GREEN,
                      linewidths=.8,linestyles='-.')
    ax.set(ylim=(16,-3),xlim=(xe[0],xe[-1]),xlabel=r'$(g-r)_0$ (mag)',ylabel=r'$M_g$ (mag)',title='Absolute luminosity')
    axes[0,1].text(.03,.965,'20σ: 50%, 90%',color=ORANGE,transform=axes[0,1].transAxes,va='top',fontsize=6.3)
    axes[0,1].text(.03,.865,'W1 ≥50% (N ≥50)',color=GREEN,transform=axes[0,1].transAxes,va='top',fontsize=6.3)
    vmax=max(m.get_clim()[1] for m in meshes)
    for m in meshes:m.set_clim(1,vmax)
    fig.colorbar(meshes[0],cax=fig.add_axes([.925,.58,.011,.29]),ticks=LogLocator(base=10,numticks=5)).set_label('Sources per bin',fontsize=7)
    mg=np.r_[-np.inf,np.arange(-10.,21.,.25),np.inf]
    for ax,(gr,rz,title) in zip(axes[1],[(1,1,'0.0–0.5 / 0.0–0.3'),(2,2,'0.5–0.8 / 0.3–0.6'),(3,3,'0.8–1.4 / 0.6–1.0')]):
        dom=lf[(lf.gr==gr)&(lf.rz==rz)]
        traces=[('gaia20',BLUE,'-','≥20σ'),('extra10_20',ORANGE,'--','10–20σ'),('w1',GREEN,'-.','Reliable W1')]
        bounds=[]
        for pool,colour,ls,label in traces:
            h=dom[dom.pool==pool].groupby('mg').n.sum().reindex(range(len(mg)-1),fill_value=0).to_numpy()
            if not h.sum():continue
            x=(mg[1:-2]+mg[2:-1])/2
            ax.step(x,h[1:-1]/(.25*h.sum()),where='mid',c=colour,ls=ls,label=label,lw=1.3)
            bounds.extend(np.interp([.003,.997],np.cumsum(h[1:-1])/max(1,h[1:-1].sum()),x))
        if bounds:ax.set_xlim(min(bounds)-.25,max(bounds)+.25)
        ax.set(xlabel='$M_g$ (mag)',title=title,ylim=(0,None));ax.yaxis.set_major_locator(MaxNLocator(4))
    axes[1,0].set_ylabel('Probability per mag')
    handles,labels=axes[1,-1].get_legend_handles_labels()
    fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,.005),frameon=False,ncol=3,fontsize=7)
    save(fig,out,'F1_Gaia_coverage_and_luminosity')


def field(tab,out):
    d=pd.read_csv(tab/'fixed_review_fields_density.csv.gz');t=pd.read_csv(tab/'fixed_review_fields_trend.csv.gz')
    fig=plt.figure(figsize=np.array([180,140])/25.4)
    grid=fig.add_gridspec(2,3,height_ratios=[3.2,1.15],left=.08,right=.905,top=.89,bottom=.095,wspace=.34,hspace=.55)
    edges=np.geomspace(.05,40,76);meshes=[]
    pairs=[('Gaia-C10','Gaia-CM10'),('Gaia-CM10','Gaia-CM20'),('Gaia-Wopt10','Gaia-W1CM10')]
    for j,(base,cand) in enumerate(pairs):
        inner=grid[j].subgridspec(2,1,height_ratios=(3,1),hspace=.07);ax=fig.add_subplot(inner[0]);rail=fig.add_subplot(inner[1],sharex=ax)
        data=d[(d.model==cand)&(d.pair==j)].copy()
        data['x']=np.sqrt(data.x0*data.x1);data['y']=np.sqrt(data.y0*data.y1)
        # Use the robust plotting domain of the two distances; keep full tails in the tables.
        if len(data):
            calc=lambda s:np.interp([.004,.996],np.cumsum(s.weight)/s.weight.sum(),s['v'])
            span=np.r_[calc(data.assign(v=data.x).sort_values('v')),calc(data.assign(v=data.y).sort_values('v'))]
            lo=max(.05,min(span)*.9);hi=min(40,max(span)*1.1)
        else:lo,hi=.1,10.
        meshes.append(rect(ax,data,'x','y','weight',(edges,edges),cmap='Greys',norm=LogNorm(1,2)))
        ax.plot([lo,hi],[lo,hi],color=ORANGE,ls='--',lw=.9);ax.set(xscale='log',yscale='log',xlim=(lo,hi),ylim=(lo,hi),
              title=[r'Apparent $g_0$', 'Parallax threshold','W1 information'][j])
        ax.text(.94,.91,'1:1',transform=ax.transAxes,ha='right',color=ORANGE,fontsize=6.3)
        # Residual trends use the same reference-distance coordinate as the upper density.
        for name in (base,cand):
            a=t[(t.pair==j)&(t.model==name)&(t.axis=='distance')&(t.n>=12)].sort_values('low')
            c,s=STYLE[name];rail.plot(np.sqrt(a.low*a.high),100*a.p50,c=c,ls=s,lw=1.35)
        rail.axhline(0,color='.55',lw=.55);rail.yaxis.set_major_locator(MaxNLocator(3))
        rail.set_xlabel('Reference distance (kpc)');ax.tick_params(labelbottom=False)
        if j==0:ax.set_ylabel('Photometric distance (kpc)');rail.set_ylabel('Residual (%)')
        bottom=fig.add_subplot(grid[1,j]);axis=('r','gr','r')[j]
        for name in (base,cand):
            a=t[(t.pair==j)&(t.model==name)&(t.axis==axis)&(t.n>=20)].sort_values('low')
            c,s=STYLE[name];x=(a.low+a.high)/2
            bottom.plot(x,100*a.p50,c=c,ls=s,lw=1.2)
        bottom.axhline(0,color='.55',lw=.55);bottom.set_xlabel(r'$(g-r)_0$ (mag)' if j==1 else 'Observed $r$ (mag)')
        bottom.yaxis.set_major_locator(MaxNLocator(4))
        if j==0:bottom.set_ylabel('Residual (%)')
    vm=max([v.weight.max() for _,v in d.groupby('model')]+[2])
    for m in meshes:m.set_clim(1,vm)
    fig.colorbar(meshes[-1],cax=fig.add_axes([.93,.39,.011,.37]),ticks=LogLocator(base=10,numticks=4)).set_label('Weighted sources per bin',fontsize=7)
    legend(fig,['Gaia-C10','Gaia-CM10','Gaia-CM20','Gaia-Wopt10','Gaia-W1CM10']);save(fig,out,'F2_Field_distance_comparisons')


def clusters(tab,out):
    a=pd.read_csv(tab/'fixed_review_clusters_sequence.csv.gz')
    names=('Gaia-C10','Gaia-CM10','G','K_population_G_space','K')
    fig=plt.figure(figsize=np.array([180,140])/25.4);grid=fig.add_gridspec(2,2,left=.085,right=.975,bottom=.075,top=.9,wspace=.22,hspace=.44)
    for j,system in enumerate(('M13','M30','M92','NGC_6362')):
        inner=grid[j//2,j%2].subgridspec(2,1,height_ratios=(3,1),hspace=.06);ax=fig.add_subplot(inner[0]);rail=fig.add_subplot(inner[1],sharex=ax)
        for n in names:
            frame='physical_members' if n in ('G','K_population_G_space','K') else 'common'
            b=a[(a.system==system)&(a.model==n)&(a.frame==frame)&(a.n>=6)].sort_values('low')
            b=b.set_index('low').reindex(np.arange(12,21,.25));c,s=STYLE[n];x=b.index.to_numpy()+.125
            ax.plot(x,b.p50,c=c,ls=s,lw=1.35);rail.plot(x,b.window_mean,c=c,ls=s,lw=1.1)
            if n=='Gaia-CM10':ax.fill_between(x,b.p16.to_numpy(),b.p84.to_numpy(),color=c,alpha=.10,lw=0)
        own=a[(a.system==system)&(a.model=='Gaia-C10')&(a.frame=='C10_supported')&(a.n>=6)]
        common=a[(a.system==system)&(a.model=='Gaia-C10')&(a.frame=='common')&(a.n>=6)]
        own=own[~own.low.isin(common.low)]
        ax.plot(own.low+.125,own.p50,'.',color='.4',ms=2.7)
        rail.plot(own.low+.125,own.window_mean,'.',color='.4',ms=2.7)
        ax.axhline(0,color='.5',lw=.6);ax.tick_params(labelbottom=False);rail.set_ylim(-.03,1.03);rail.set_yticks([0,.5,1])
        ax.set_title(system.replace('_',' '));ax.yaxis.set_major_locator(MaxNLocator(4));rail.set_xlabel('Observed $r$ (mag)')
        if j%2==0:ax.set_ylabel(r'$\mu_{\rm phot}-\mu_{\rm cl}$ (mag)');rail.set_ylabel(r'$P_{\pm0.5}$')
    extra=Line2D([],[],color='.4',ls='none',marker='.',ms=4,label='C10 only')
    legend(fig,names,extra=[extra]);save(fig,out,'F3_Cluster_distance_sequences')


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('table_dir',type=Path);ap.add_argument('figure_dir',type=Path);args=ap.parse_args()
    repo=Path(__import__('photdis_figure_style').__file__).resolve().parents[1]
    key='scripts/photdis_figure_style.py'
    assert sha(repo/key)==json.loads((repo/'configs/v3_10_figure_style.json').read_text())['files'][key]
    args.figure_dir.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(FIG_STYLE):
        coverage(args.table_dir,args.figure_dir);field(args.table_dir,args.figure_dir);clusters(args.table_dir,args.figure_dir)
