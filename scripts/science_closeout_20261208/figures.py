"""Render the two physical figures and the updated distance-selection figure."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

import photdis_final_v2_figures as art

REPO=Path(__file__).resolve().parents[2]
DATA=REPO/'manifests/science_closeout_20261208'
OUT=REPO/'figures/science_closeout_20261208'


def save(fig,name):
    fig.savefig(OUT/(name+'.pdf'),dpi=450)
    fig.savefig(OUT/(name+'.png'),dpi=300)
    plt.close(fig)


def paired():
    table=pd.read_csv(DATA/'physical_paired.csv')
    table=table[table.reference.isin(['chosen','cluster'])].set_index('domain')
    labels=['ordinary dwarfs','metal-poor dwarfs','giants at 5–10 kpc','NGC_6362','M13','M92','M30']
    label=['Ordinary dwarfs','Metal-poor dwarfs','Giants, 5–10 kpc','NGC 6362','M13','M92','M30']
    q=table.loc[labels]
    y=np.arange(len(q))
    fig=art.figure(120)
    metrics=(('bias','Median modulus residual (mag)',1,0),
             ('tail','Severe-error fraction (%)',100,None),
             ('score_gain','Physical minus empirical log score (nat)',1,0),
             ('observed68','Observed central 68% coverage (%)',100,68))
    for i,(key,labelx,scale,guide) in enumerate(metrics):
        left=(39,111)[i%2]
        panel=art.ax_mm(fig,left,(68,18)[i//2],60,38)
        panel.axhspan(2.5,6.5,color='#f1f1f1',lw=0)
        if guide is not None:
            art.line(panel,guide,True)
        if i==2:
            point=q[key].to_numpy()
            low=q[key+'_lo'].to_numpy()
            high=q[key+'_hi'].to_numpy()
            panel.errorbar(point,y,xerr=np.maximum(0,[point-low,high-point]),fmt='d',c=art.TEAL,ms=3,lw=.9,capsize=2)
        else:
            panel.plot(np.stack([q['A_'+key],q['B_'+key]])*scale,
                       np.stack([y-.13,y+.13]),color='#bcbcbc',lw=.55,zorder=1)
            # An offset on the categorical axis separates the two methods.
            for name,color,marker,dy in [('A',art.BLUE,'o',-.13),('B',art.ORANGE,'s',.13)]:
                prefix=name+'_'+key
                point=q[prefix].to_numpy()*scale
                lo=q[prefix+'_lo'].to_numpy()*scale
                hi=q[prefix+'_hi'].to_numpy()*scale
                panel.errorbar(point,y+dy,xerr=np.maximum(0,[point-lo,hi-point]),fmt=marker,c=color,ms=3,lw=.9,capsize=2)
        panel.set(ylim=(6.55,-.55),yticks=y,xlabel=labelx)
        panel.set_yticklabels([f'{name} ({n:,})' for name,n in zip(label,q.n)] if i%2==0 else [])
        panel.tick_params(axis='y',labelsize=7.5)
        if key in ('tail','observed68'):
            panel.set_xlim(-3,103)
        art.letter(panel,'abcd'[i],(.03,1.13))
    handles=[Line2D([],[],ls='',marker=m,color=c,ms=4) for m,c in [('o',art.BLUE),('s',art.ORANGE),('d',art.TEAL)]]
    fig.legend(handles,['Empirical colours','Physical flux posterior','Paired score difference'],loc='upper center',
               bbox_to_anchor=(.61,.972),ncol=3,frameon=False)
    save(fig,'P1_physical_distance_validation')


def sensitivity(example_path=None):
    table=pd.read_csv(DATA/'prior_strata.csv').set_index('domain')
    example=art.read(DATA/'prior_examples.npz' if example_path is None else example_path)
    r=['<16','16–18','18–20','20–21','21–23']
    colour=['<0','0–0.5','0.5–0.8','0.8–1.4','1.4–2','≥2']
    grid=np.full((5,6),np.nan)
    labels={}
    for i in range(4):
        for j in range(6):
            key=f'{i}/{j}'
            if key in table.index and not table.loc[key,'low_statistics']:
                grid[i,j]=table.loc[key,'fraction']
                labels[i,j]=int(table.loc[key,'n'])
    faint=pd.read_csv(DATA/'prior_overall_and_faint.csv').iloc[1]
    if faint.ess>=20 and faint.blocks>=3:
        grid[4,:]=faint.fraction
    fig=art.figure(104)
    a=art.ax_mm(fig,14,18,67,67)
    cmap=plt.colormaps['viridis'].copy()
    cmap.set_bad('#e7e7e7')
    im=a.imshow(100*grid,origin='upper',extent=(0,6,5,0),cmap=cmap,
                vmin=0,vmax=max(10,10*np.ceil(.1*np.nanmax(100*grid))) if np.isfinite(grid).any() else 10,
                interpolation='nearest',aspect='auto')
    a.set(xticks=np.arange(6)+.5,xticklabels=colour,yticks=np.arange(5)+.5,yticklabels=r,
          xlabel='Dereddened $(g-r)_0$',ylabel='Observed $r$ (mag)')
    a.tick_params(axis='x',labelsize=7)
    for (i,j),n in labels.items():
        value=grid[i,j]*100
        ink='white' if im.norm(value)<.6 else 'black'
        a.text(j+.5,i+.5,str(n),ha='center',va='center',fontsize=7,color=ink)
    if np.isfinite(grid[4,0]):
        a.text(3,4.5,f'All colours ({int(faint.n)})',ha='center',va='center',fontsize=7,color='white')
    art.letter(a,'a',(.01,1.09))
    art.bar(fig,im,84,18,67,'Prior-sensitive sources (%)')
    col=[art.GREY,art.ORANGE,art.BLUE,art.TEAL]
    style=['-','-','--','-.']
    legend=['Baseline population','Broad age and metallicity','Half halo normalization','Double halo normalization']
    for i,(pdf,gr,mag,use_w1) in enumerate(zip(example['pdf'],example['gr'],example['r'],example['use_w1'])):
        bottom=(58,18)[i]
        ax=art.ax_mm(fig,108,bottom,64,26)
        edge=example['edges']
        for w,c,ls in zip(pdf,col,style):
            ax.stairs(w/np.diff(edge),edge,color=c,lw=1.1,ls=ls)
        q=np.array([np.interp([.001,.999],np.r_[0,np.cumsum(w)],edge) for w in pdf])
        lo,hi=np.floor(q.min()-.05),np.ceil(q.max()+.05)
        ax.set(xlim=(lo,hi),xlabel='Distance modulus (mag)' if i==1 or len(example['pdf'])==1 else None,
               ylabel='Density (mag$^{-1}$)',ylim=(0,None))
        text='Optical + 3.4 μm' if use_w1 else 'Optical'
        if example_path is None:
            ax.set_title(f'{text}, $g-r={gr:.2f}$, $r={mag:.2f}$',fontsize=8)
        else:
            mechanism=('Same high-gravity branch','Luminosity-branch exchange')[i]
            ax.set_title(mechanism,fontsize=8.5)
            xpos,ypose,align=(.97,.94,'right') if i==0 else (.11,.84,'left')
            ax.text(xpos,ypose,f'{text}, $g-r={gr:.2f}$',transform=ax.transAxes,
                    ha=align,va='top',fontsize=6.8)
            if np.isfinite(example['ref_mu'][i]+example['ref_sigma'][i]):
                center,sigma=example['ref_mu'][i],example['ref_sigma'][i]
                ax.axvspan(center-sigma,center+sigma,color=art.GREY,alpha=.15,lw=0)
        art.letter(ax,'bc'[i],(.02,.96))
    handles=[Line2D([],[],c=c,ls=s,lw=1.2) for c,s in zip(col,style)]
    fig.legend(handles,legend,ncol=2,frameon=False,loc='upper center',bbox_to_anchor=(.53,.99),fontsize=7.2)
    save(fig,'P2_distance_prior_sensitivity')


def migration():
    products=art.read(DATA/'distance_selection_matrices.npz')
    q=pd.read_csv(DATA/'distance_selection_response.csv')
    fig=art.figure(112)
    ticks=['<0.5','0.5–1','1–2','2–5','5–10','10–20','20–50','≥50']
    titles=[('Ordinary dwarfs',0),('Metal-poor dwarfs',1),('Intermediate gravity',4),('Giants',3)]
    for i,(label,k) in enumerate(titles):
        a=art.ax_mm(fig,[19,71][i%2],[63,15][i//2],38,38)
        m=products['specdis_empirical_forward'][3,k]
        im=art.density(a,np.arange(9),np.arange(10),m,Normalize(0,1),positive=False)
        a.set(xticks=np.arange(8)+.5,xticklabels=ticks,yticks=np.arange(9)+.5,
              yticklabels=ticks+['No PDF'],title=label)
        a.tick_params(axis='x',labelrotation=55,labelsize=7,labelbottom=i>=2)
        a.tick_params(axis='y',labelsize=7,labelleft=i%2==0)
        if i>=2:
            a.set_xlabel('Reference distance (kpc)')
        if i%2==0:
            a.set_ylabel('Assigned distance (kpc)')
        art.letter(a,'abcd'[i])
    art.bar(fig,im,111,15,86,'Assignment probability')
    selector='assigned_5_10_from_reference_5_10'
    a=art.ax_mm(fig,137,52,34,42)
    palette={'empirical':art.GREY,'disk_rich':art.BLUE,'halo_rich':art.ORANGE}
    for j,(scenario,color) in enumerate(palette.items()):
        for i,(ref,mark) in enumerate([('specdis','o'),('spdist','s')]):
            row=q[(q.reference==ref)&(q.scenario==scenario)&(q.response==selector)].iloc[0]
            a.errorbar(100*row.estimate,j+(i-.5)*.20,xerr=100*np.maximum(0,[[row.estimate-row.lo],[row.hi-row.estimate]]),
                       ms=3,fmt=mark,c=color,capsize=2)
    a.set(xlabel='Same reference layer (%)',xlim=(33,65),ylim=(2.6,-.6),yticks=[0,1,2],
          yticklabels=['Empirical','Disk-rich','Halo-rich'],title='Assigned 5–10 kpc')
    a.tick_params(axis='y',labelsize=7)
    handles=[Line2D([],[],c=art.GREY,ls='',marker=m,ms=3) for m in ('o','s')]
    a.legend(handles,['SpecDis','SPDist'],loc='lower center',bbox_to_anchor=(.5,-.65),frameon=False)
    art.letter(a,'e',(.03,.985))
    save(fig,'Final_A_distance_selection')


if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    paired()
    sensitivity()
    migration()
