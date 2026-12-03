"""Render three science plates from the published compact tables."""
from pathlib import Path
import sys
import hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from photdis_advisor_figures import FIG_STYLE,save
from photdis_figure_style import BLUE,ORANGE,GREEN,GRAY
ROOT=Path(__file__).resolve().parents[2];T=ROOT/'manifests/mixed_sky_20261203';F=ROOT/'figures/mixed_sky_20261203'
MODELS={'Gaia-C10':(BLUE,':','Gaia C'),'Gaia-CM10':(ORANGE,'--','Gaia CM'),'Mix-C10':(GREEN,'-.','Mixed C'),'Mix-CM10':('#634994','-','Mixed CM')}
def table(name):return pd.read_csv(T/name)
def legend(names):
    return [Line2D([],[],color=MODELS[k][0],ls=MODELS[k][1],label=MODELS[k][2],lw=1.5) for k in names]
def rebin_probability(centers,mass,edges):
    # The source histogram has uniform 0.1 mag bins. Integrate partial bins exactly.
    centers=np.asarray(centers);mass=np.asarray(mass)
    overlap=np.clip((edges[:,None]-centers[None,:]+.05)/.1,0.,1.)
    return np.diff(overlap@mass)/np.diff(edges)
def render_mechanism():
    subjects=table('mechanism_targets.csv');h=table('mechanism_histograms.csv.gz');near=table('mechanism_neighbours.csv.gz');p=table('mechanism_distances.csv.gz')
    fig,grid=plt.subplots(3,3,figsize=np.array([180,153])/25.4,gridspec_kw=dict(height_ratios=[1,.95,1]))
    fig.subplots_adjust(left=.09,right=.98,top=.91,bottom=.09,hspace=.72,wspace=.37)
    for j,(cat,title) in enumerate([('M13','M13 main sequence'),('faint_field_failure','Faint field star'),('near_Gaia','Nearby Gaia control')]):
        q=subjects[subjects.category==cat].sort_values('g0');star=q.iloc[(len(q)-1)//2];target=int(star.ls_id)
        # Keep integer identities in tabular comparisons; the mixed Series also has string columns.
        ax,bx,cx=grid[:,j];ax.set_title(title)
        for model in ['Gaia-C10','Gaia-CM10']:
            col,ls,_=MODELS[model]
            n=near[(near.target==target)&(near.model==model)]
            ax.scatter(n.g0,n.Mg,c=col,s=6,alpha=.37,edgecolors='none',rasterized=True)
            v=h[(h.target==target)&(h.model==model)&(h.component=='128 tree leaves')]
            bins=np.arange(-6,20.251,.25)
            y=rebin_probability(v.Mg,v.probability,bins);bx.stairs(y,bins,color=col,ls=ls,lw=1.35)
            v=p[(p.target==target)&(p.model==model)]
            e=np.arange(-2,24.151,.15);y=rebin_probability(v.mu,v.probability,e)
            cx.stairs(y,e,color=col,ls=ls,lw=1.35)
        mg=star.g0-star.mu_ref
        ax.plot(star.g0,mg,'k*',ms=7);ax.set_xlabel('$g_0$ (mag)');ax.invert_yaxis()
        bx.axvline(mg,c='.2',lw=.8);cx.axvline(star.mu_ref,c='.2',lw=.8)
        for a,x in [(bx,'$M_g$ (mag)'),(cx,'Distance modulus (mag)')]:
            a.set_ylim(bottom=0);a.set_xlabel(x);a.yaxis.set_major_locator(MaxNLocator(3))
        def lim(data,col,ref):
            data=data.sort_values(col);cdf=data.probability.cumsum()/data.probability.sum()
            vv=np.interp([.004,.996],cdf,data[col]);return min(ref,vv[0])-.45,max(ref,vv[1])+.45
        bx.set_xlim(lim(h[(h.target==target)&(h.component=='128 tree leaves')],'Mg',mg))
        cx.set_xlim(lim(p[p.target==target],'mu',star.mu_ref))
    grid[0,0].set_ylabel('Training $M_g$ (mag)');grid[1,0].set_ylabel('Leaf density\n(mag$^{-1}$)');grid[2,0].set_ylabel('Distance PDF\n(mag$^{-1}$)')
    fig.legend(handles=legend(['Gaia-C10','Gaia-CM10'])+[Line2D([],[],c='.2',marker='*',ls='-',lw=.8,label='External reference')],loc='upper center',bbox_to_anchor=(.5,1),frameon=False,ncol=3)
    save(fig,F,'F1_Luminosity_branch')
def render_transfer():
    seq=table('paired_sequences.csv.gz')
    fig,axes=plt.subplots(3,2,figsize=np.array([180,147])/25.4)
    fig.subplots_adjust(left=.11,right=.98,top=.89,bottom=.09,hspace=.49,wspace=.31)
    for ax,group,val,title in zip(axes.flat,['field','field','M13','M30','M92','NGC_6362'],['median','tail']+['median']*4,['Field distance bias','Field severe errors','M13','M30','M92','NGC 6362']):
        for name,(col,ls,lab) in MODELS.items():
            a=seq[(seq.group==group)&(seq.model==name)&(seq.n>=8)].set_index('lo').reindex(np.arange(13,21,.25));x=a.index+.125
            ax.plot(x,100*a[val] if val=='tail' else a[val],color=col,ls=ls,lw=1.35,marker='o',ms=2.0)
        ax.set_title(title,fontsize=8.5)
        if val!='tail':ax.axhline(0,c='.45',lw=.65)
        ax.yaxis.set_major_locator(MaxNLocator(4));ax.set_ylabel('Severe errors (%)' if val=='tail' else 'Median $\\Delta\\mu$ (mag)')
    for ax in axes[-1]:ax.set_xlabel('Observed $r$ (mag)')
    fig.legend(handles=legend(MODELS),loc='upper center',ncol=4,frameon=False)
    save(fig,F,'F2_Field_and_cluster_transfer')
def render_sky():
    env=table('block_environment.csv.gz').query("role=='fixed_review_fields'")
    blocks=table('sky_fixed_review_fields_sky_blocks.csv.gz')
    stream=table('stream_members.csv.gz')
    fig,axes=plt.subplots(2,2,figsize=np.array([180,117])/25.4)
    fig.subplots_adjust(left=.12,right=.88,bottom=.13,top=.91,wspace=.35,hspace=.62)
    for j,parent in enumerate(['Gaia-CM10','Mix-CM10']):
        name=parent+'-Omega';tag=name+'__'+parent
        b=blocks[(blocks.pair==tag)&(blocks.n>=32)&(blocks.ess>=8)].merge(env[env.model==name],on='block')
        ax=axes[0,j];ax.set_title(('Gaia' if j==0 else 'Mixed')+' reference population')
        scatter=ax.scatter(b.median_angle10_deg,b.gain,c=b.spec_fraction,s=15,cmap='viridis',vmin=0,vmax=1,linewidths=0,alpha=.85)
        ax.axhline(0,color='.4',lw=.7);ax.set_xlabel('Training separation (deg)');ax.set_ylabel('Block score gain (nat)')
        ax=axes[1,j];hits=[];max_probability=0.0
        for k,col,ls in [(parent,GRAY,'--'),(name,BLUE,'-')]:
            sub=stream[stream.model==k].copy();sub['bin']=np.floor(sub.phi1/5)
            group=sub.groupby('bin').window_mass.agg(['mean','count']);group=group[group['count']>=2].reindex(np.arange(-10,1))
            max_probability=max(max_probability,group['mean'].max())
            ax.plot(5*group.index+2.5,100*group['mean'],marker='o',ms=3,lw=1.2,c=col,ls=ls,label='With direction' if k==name else 'Photometry')
            hits.append(len(sub))
        assert hits[0]==hits[1];ax.set(xlabel=r'GD-1 longitude $\phi_1$ (deg)',ylabel=r'$P(|\Delta\mu|<0.5)$ (%)',ylim=(-2*max_probability,115*max_probability));ax.set_title(f'{hits[0]} supported stream members',fontsize=8)
        if j==0:ax.legend(loc='best',fontsize=6.6,frameon=False)
    cax=fig.add_axes([.902,.60,.014,.25]);cb=fig.colorbar(scatter,cax=cax);cb.set_label('Spectral reference fraction',fontsize=7)
    save(fig,F,'F3_Sky_and_GD1')
if __name__=='__main__':
    lock=json.loads((ROOT/'configs/v3_10_figure_style.json').read_text())
    for path,digest in lock['files'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    F.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(FIG_STYLE):
        render_mechanism();render_transfer();render_sky()
