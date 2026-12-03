"""Summarize all native supports conditional on external membership or observed magnitude."""
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import photdis_final_v2_figures as art

def draw(family,pdf,tab,pages,grid):
    is_field=family=='field'
    names=['production_C','CM','R_prod','Mix-CM10','Gaia-CM10','G']
    labels=['Optical colours only','Colours + apparent g (mixed references)','Colours + infrared colour when measured',
            'Colours + apparent g (7.89 million references)','Colours + apparent g (Gaia parallaxes only)','Stellar models with Galactic priors']
    colours=[art.GREY,art.RED,art.TEAL,art.BLUE,art.ORANGE,art.PURPLE]
    if is_field:
        p=pd.read_csv(tab/'fixed_review_fields_plot_roster.csv.gz').set_index('ls_id')
        groups=['All field stars','Northern imaging','Southern imaging','Stars with a reference distance']
        selectors=[np.ones(len(p),bool),p.north,~p.north,p.chosen_ref.notna()]
        native={n:pd.read_csv(tab/f'fixed_review_fields_{n}_plot.csv.gz').set_index('ls_id').supported.reindex(p.index) for n in names}
    else:
        p=pd.read_csv(tab/'cluster_roster.csv.gz').set_index('ls_id')
        p['cmd_group']=pd.read_csv(tab/'cluster_cmd_groups.csv.gz').set_index('ls_id').cmd_group
        groups=['NGC_6362','M13','M92','M30'];selectors=[p.system==g for g in groups]
        native={n:p.index.isin(pd.read_csv(tab/f'cluster_{n}_plot.csv.gz',usecols=['ls_id']).ls_id) for n in names}
    fig=art.figure(130);rows=[];weight=p.weight.to_numpy() if is_field else np.ones(len(p))
    for j,(name,sel) in enumerate(zip(groups,selectors)):
        a=art.ax_mm(fig,15+(j%2)*83,66-(j//2)*49,68,30)
        edge=np.arange(13.,23.51,.5)
        for n,label,color,ls in zip(names,labels,colours,['--','-.','-','-','-','--']):
            frac=[]
            for lo,hi in zip(edge[:-1],edge[1:]):
                ok=sel&(p.common_observed_r>=lo)&(p.common_observed_r<hi);count=int(ok.sum());supported=int((ok&native[n]).sum())
                fraction=np.average(np.asarray(native[n])[ok],weights=weight[ok]) if count else np.nan
                frac.append(fraction if count>=12 else np.nan);rows.append(dict(group=name,stratum='magnitude',model=n,low=lo,high=hi,parent=count,supported=supported,missing=count-supported,fraction=fraction))
            a.plot((edge[:-1]+edge[1:])/2,100*np.asarray(frac),ls,color=color,lw=1.25)
            if not is_field:
                for phase in ['main_sequence','turnoff_or_other_high_gravity','evolved_low_gravity','off_locus']:
                    ok=sel&(p.cmd_group==phase);total=int(ok.sum());hits=int((ok&native[n]).sum())
                    rows.append(dict(group=name,stratum=phase,model=n,low=np.nan,high=np.nan,parent=total,supported=hits,missing=total-hits,fraction=hits/total if total else np.nan))
        a.set(title=name.replace('_',' '),xlabel='Observed $r$ (mag)',ylabel='Stars with a distance estimate (%)',ylim=(-2,103),xlim=(max(13,p.loc[sel,'common_observed_r'].min()-.2),p.loc[sel,'common_observed_r'].max()+.15))
    fig.legend([Line2D([],[],color=c,lw=1.2,ls=ls) for c,ls in zip(colours,['--','-.','-','-','-','--'])],labels,ncol=2,loc='upper center',frameon=False)
    pdf.savefig(fig,dpi=450);fig.savefig(pages/(family+'_support.png'),dpi=300);plt.close(fig)
    pd.DataFrame(rows).to_csv(tab/(family+'_coverage_profile.csv'),index=False)
    if not is_field:
        data=pd.DataFrame(rows);phases=['main_sequence','turnoff_or_other_high_gravity','evolved_low_gravity','off_locus']
        fig=art.figure(130);tiles={}
        for j,name in enumerate(groups):
            a=art.ax_mm(fig,16+(j%2)*84,70-(j//2)*51,66,32)
            q=data[data.group==name].pivot_table(index='model',columns='stratum',values='fraction')
            v=100*q.reindex(index=names,columns=phases).to_numpy();tiles[name]=v
            for k,c in enumerate(colours):
                a.scatter(np.arange(4)+(k-2.5)*.048,v[k],s=11,facecolor=c,edgecolors='none')
            a.set(title=name.replace('_',' '),xticks=range(4),xticklabels=['Main seq.','Turnoff / SG','Low gravity','Off locus'],
                  ylabel='Members with a distance (%)',ylim=(-3,105),xlim=(-.35,3.35))
            a.tick_params(labelsize=7)
        fig.legend([Line2D([],[],marker='o',ls='none',c=c,ms=4) for c in colours],labels,ncol=2,loc='upper center',frameon=False)
        pdf.savefig(fig,dpi=450);fig.savefig(pages/'cluster_phase_support.png',dpi=300);plt.close(fig)
        np.savez_compressed(grid/'cluster_phase_support.npz',**tiles)
