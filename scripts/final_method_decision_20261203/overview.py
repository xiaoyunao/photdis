"""Four scientific comparisons on identical field stars and M30 members."""
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from plates import TAB,FIG,C,art,ident


def run():
    methods = [C,'CM','R_prod']
    colors = [art.BLUE,art.RED,art.TEAL]
    styles = ['--','-','-.']
    labels = ['Optical colours only','Optical colours + apparent g magnitude','Optical colours + infrared colour when measured']
    field = pd.read_csv(TAB/'fixed_review_fields_plot_roster.csv.gz').set_index('ls_id')
    members = pd.read_csv(TAB/'cluster_roster.csv.gz').set_index('ls_id')
    field_models = {n:pd.read_csv(TAB/f'fixed_review_fields_{n}_plot.csv.gz').set_index('ls_id') for n in methods}
    cluster_models = {n:pd.read_csv(TAB/f'cluster_{n}_plot.csv.gz').set_index('ls_id') for n in methods}
    field_ids = field.index[field.chosen_ref.notna() & np.logical_and.reduce([f.supported for f in field_models.values()])]
    cluster_ids = members[members.system=='M30'].index
    for f in cluster_models.values():
        cluster_ids = cluster_ids.intersection(f.index)
    fig = art.figure(136)
    fig.text(.50,.966,'Does apparent brightness or infrared colour improve photometric distances?',ha='center',fontsize=11.5)
    fig.legend([Line2D([],[],color=c,ls=s,lw=1.4) for c,s in zip(colors,styles)],labels,loc='upper center',
               bbox_to_anchor=(.5,.945),ncol=2,frameon=False,fontsize=8)
    fig.text(.5,.835,'All three infer luminosity before converting apparent magnitude to distance.',ha='center',fontsize=8)
    fig.text(.5,.803,'The infrared model adds z − [3.4 μm] at r < 21 when reliable measurements are available.',ha='center',fontsize=8)
    rows = []
    for col,(title,t,ids,ref,arms) in enumerate([('Field reference stars',field,field_ids,'chosen_ref',field_models),
                                                 ('M30 cluster members',members,cluster_ids,'mu',cluster_models)]):
        top = art.ax_mm(fig,17+83*col,63,65,32)
        bottom = art.ax_mm(fig,17+83*col,15,65,32,sharex=top)
        top.set_title(f'{title}  ·  {len(ids):,} stars')
        top.tick_params(labelbottom=False)
        bottom.set_xlabel('Observed $r$ (mag)')
        top.set_ylabel('Median distance error (%)')
        bottom.set_ylabel('Large distance errors (%)' if col==0 else 'Probability at cluster distance (%)')
        for n,c,ls in zip(methods,colors,styles):
            r=t.loc[ids,'common_observed_r']
            mu=arms[n].loc[ids,'mu50']-t.loc[ids,ref]
            weight=t.loc[ids,'weight'] if col==0 else pd.Series(1.,index=ids)
            x=[]; med=[]; extra=[]
            edges=np.arange(15,21.01,.25)
            for lo,hi in zip(edges[:-1],edges[1:]):
                ok=(r>=lo)&(r<hi)
                w=weight[ok].to_numpy()
                enough=ok.sum()>=20 and art.ess(w)>=12
                delta=mu[ok].to_numpy()
                m=(100*art.wq([.5],np.expm1(np.log(10)*delta/5),w)[0]) if enough else np.nan
                if enough:
                    v=100*np.average(abs(delta)>1,weights=w) if col==0 else 100*np.mean(arms[n].loc[ids[ok],'window'])
                else:
                    v=np.nan
                rows.append(dict(domain=title,model=n,r_low=lo,r_high=hi,n=ok.sum(),ess=art.ess(w),
                                 median_distance_error_pct=m,large_error_pct=v if col==0 else np.nan,
                                 cluster_window_pct=v if col==1 else np.nan,ids=ident(ids[ok])))
                x.append((lo+hi)/2);med.append(m);extra.append(v)
            top.plot(x,med,ls,c=c,lw=1.25);bottom.plot(x,extra,ls,c=c,lw=1.25)
        top.axhline(0,c='.5',lw=.65)
        for ax,letter in [(top,'ab'[col]),(bottom,'cd'[col])]:
            ax.yaxis.set_major_locator(MaxNLocator(5));art.letter(ax,letter)
        bottom.set_ylim(bottom=-1)
    fig.text(.5,.025,'Large errors have |Δμ| > 1 mag. Cluster probability is integrated within ±0.5 mag of the external distance modulus.',ha='center',fontsize=7.2)
    fig.savefig(FIG/'Advisor_comparison_overview.pdf',dpi=450)
    fig.savefig(FIG/'Advisor_comparison_overview.png',dpi=300)
    plt.close(fig)
    pd.DataFrame(rows).to_csv(TAB/'overview_profiles.csv',index=False)


if __name__=='__main__':
    run()
