"""Author-style paired distance and external cluster-sequence atlases."""
import sys
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator
import photdis_final_v2_figures as art

GROUP='final_method_decision_20261203'
ROOT=Path(__file__).resolve().parents[2]
TAB=ROOT/'manifests'/GROUP
FIG=ROOT/'figures'/GROUP
PAGES=FIG/'pages'
GRID=TAB/'figure_data'
C='production_C'
METHODS=[C,'CM','R_prod','Mix-CM10','G','Gaia-CM10','Mix-CM10-Omega','H']
LABEL={C:'Optical colours only','CM':'Optical colours + apparent g magnitude','R_prod':'Optical colours + infrared colour when measured',
       'Mix-CM10':'Optical colours + apparent g magnitude','Gaia-CM10':'Optical colours + apparent g magnitude',
       'Mix-CM10-Omega':'Optical colours + apparent g magnitude + sky position','G':'Stellar models with a disk and halo',
       'H':'Stellar models with a halo population','K':'Stellar models with known cluster age and metallicity'}
DETAIL={
    C:'Gaia and spectroscopic distances calibrate absolute magnitude from (g − r) and (r − z).',
    'CM':'Gaia and spectroscopic distances calibrate absolute magnitude from both optical colours and apparent g.',
    'R_prod':'At r < 21, add z − [3.4 μm] when reliable infrared photometry is available; otherwise use optical colours alone.',
    'Mix-CM10':'Calibration uses 7.89 million Gaia and spectroscopic distances, with equal weight per star.',
    'Gaia-CM10':'Calibration uses 6.49 million Gaia parallaxes, with equal weight per star.',
    'Mix-CM10-Omega':'Calibration uses 7.89 million Gaia and spectroscopic distances and includes Galactic longitude and latitude.',
    'G':'Optical fluxes are fitted to stellar evolution tracks with disk and halo density and population priors.',
    'H':'Optical fluxes are fitted to stellar evolution tracks with a Galactic halo density and population prior.',
    'K':'Optical fluxes are fitted using the cluster population; the external cluster distance is used for comparison.'}
CHANNELS=['gaia','specdis','spdist'];TITLES=['Gaia geometry','SpecDis','SPDist']
SYSTEMS=['NGC_6362','M13','M92','M30']
RULES=[((-1.45,.40),(-1.45,1.30),(-1.6,1.6)),((-1.2,2),(-1.2,1.7),(-6,2)),((-.7,2),(-.7,1.7),(-6,2))]
def ident(values):
    return sha256(np.ascontiguousarray(values,dtype='int64').view('u1')).hexdigest()
def table(name):return pd.read_csv(TAB/name)
def bins(lo,hi,step):
    return np.linspace(lo,hi,max(2,int(np.ceil((hi-lo)/step))+1))
def limits(vec,step):
    return np.floor(np.nanmin(vec)/step)*step,np.ceil(np.nanmax(vec)/step)*step
PUBLIC_NAMES={'production_C':'optical_colours','CM':'optical_colours_and_apparent_g','R_prod':'optical_and_infrared_colours',
              'Mix-CM10':'colours_and_apparent_g_expanded_references','G':'disk_and_halo_stellar_models',
              'Gaia-CM10':'colours_and_apparent_g_gaia_references','Mix-CM10-Omega':'colours_apparent_g_and_sky_position',
              'H':'halo_stellar_models','K':'known_cluster_population','all_common':'colours_and_apparent_g_same_stars_all_methods'}

def png_name(stem):
    family,view,order,method=stem.split('_',3)
    return '_'.join([family,view,order,PUBLIC_NAMES[method]])+'.png'

def output(fig,pdf,stem,arrays):
    pdf.savefig(fig,dpi=450)
    fig.savefig(PAGES/png_name(stem),dpi=300);plt.close(fig)
    np.savez_compressed(GRID/(stem+'.npz'),**arrays)
def legend(fig,name):
    names=[LABEL[name]] if name==C else [LABEL[name], 'Optical colours only (same stars)']
    handles=[Line2D([],[],color=art.RED,lw=1.2),Line2D([],[],color=art.BLUE,lw=1.2,ls='--')]
    fig.legend(handles[:len(names)],names,loc='upper center',ncol=len(names),frameon=False,
               bbox_to_anchor=(.5,1.006),fontsize=8.1)
    fig.text(.5,.930,DETAIL[name],ha='center',fontsize=7.5)
def note(ax,msg):
    ax.text(.97,.04,msg,ha='right',va='bottom',transform=ax.transAxes,fontsize=6.5,
            bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=1))
def fdata():
    p=table('fixed_review_fields_plot_roster.csv.gz').set_index('ls_id')
    arm={k:table(f'fixed_review_fields_{k}_plot.csv.gz').set_index('ls_id').reindex(p.index) for k in METHODS}
    assert p.index.is_unique and all(v.supported.notna().all() for v in arm.values())
    all_ok=np.logical_and.reduce([x.supported for x in arm.values()])
    output={};domains={}
    for name in METHODS+['all_common']:
        candidate='CM' if name=='all_common' else name
        ok=all_ok if name=='all_common' else arm[candidate].supported&arm[C].supported
        for ch in CHANNELS:
            ref=p[ch+'_ref'];selected=ok&ref.notna()
            data=pd.DataFrame(dict(x=(ref[selected]-10)/5,ref=ref[selected],w=p.weight[selected],block=p.sky_block[selected]))
            for lab,k in [('candidate',candidate),('base',C)]:
                data[lab]=arm[k].loc[data.index,'mu50']-data.ref
            output[name,ch]=data
    for ch in CHANNELS:
        d=pd.concat([output[k,ch] for k in METHODS])
        y=np.r_[d.x+d.candidate/5,d.x+d.base/5]
        domains[ch]=[limits(d.x,.25),limits(y,.25),limits(np.r_[d.candidate,d.base],1)]
    return output,domains
def field_atlas():
    data,full=fdata();trends={};audit=[];companions=[];names=METHODS+['all_common']
    samples={};hists=[]
    for name in names:
        for j,ch in enumerate(CHANNELS):
            d=data[name,ch]
            for line in ['candidate','base']:
                trends[name,ch,line]=art.profile(d.x.to_numpy(),d[line].to_numpy(),bins(*full[ch][0],.25),
                                     d.w.to_numpy(),24,20,d.block.to_numpy())
            for scale in ['central','full']:
                xx,yy,rr=RULES[j] if scale=='central' else full[ch]
                xe,ye,re=bins(*xx,.025),bins(*yy,.025),bins(*rr,.05)
                y=d.x+d.candidate/5
                h=art.hist(d.x,y,xe,ye,d.w);g=art.hist(d.x,d.candidate,xe,re,d.w)
                samples[name,ch,scale]=(xe,ye,re,h,g)
                if scale=='central':hists.extend([h,g])
                audit.append(dict(method=name,channel=ch,view=scale,n=len(d),ess=art.ess(d.w.to_numpy()),blocks=d.block.nunique(),
                            ids=ident(d.index),**art.audit('distance',d.x,y,xx,yy,d.w),
                            residual_outside=int(((d.candidate<rr[0])|(d.candidate>rr[1])).sum())))
    norm=art.logc(hists)
    with PdfPages(FIG/'Field_distance_comparison_atlas.pdf') as pdf:
        for scale in ['central','full']:
            for k,name in enumerate(names):
                meth='CM' if name=='all_common' else name
                fig=art.figure(93);arrays={}
                for j,ch in enumerate(CHANNELS):
                    xe,ye,re,h,g=samples[name,ch,scale];d=data[name,ch]
                    left=[15,67,119][j]
                    a=art.ax_mm(fig,left,30,45,43);b=art.ax_mm(fig,left,15,45,14,sharex=a)
                    im=art.density(a,xe,ye,h,norm);art.density(b,xe,re,g,norm)
                    a.plot([xe[0],xe[-1]],[xe[0],xe[-1]],'--',color=art.GREY,lw=.7);art.line(b)
                    for col,color,ls in [('base',art.BLUE,'--'),('candidate',art.RED,'-')]:
                        tr=trends[name,ch,col]
                        if not len(tr):continue
                        edges=bins(*full[ch][0],.25)
                        bin_index=np.clip(np.searchsorted(edges,tr[:,0],side='right')-1,0,len(edges)-2)
                        padded=np.full((len(edges)-1,8),np.nan);padded[bin_index]=tr
                        x,q=padded[:,0],padded[:,2];vis=(q>=re[0])&(q<=re[-1])
                        b.plot(x,np.where(vis,q,np.nan),ls,color=color,lw=1,marker='.',ms=2.4)
                        b.fill_between(x,padded[:,6],padded[:,7],where=vis,color=color,alpha=.15,lw=0)
                        a.plot(x,x+q/5,ls,color=color,lw=1.0)
                        if col=='candidate':
                            outside=np.isfinite(q)&~vis&(x>=xe[0])&(x<=xe[-1])
                            extreme=np.max(np.abs(q[outside])) if outside.any() else 0
                            for x0,v in zip(x[outside],q[outside]):
                                if xe[0]<=x0<=xe[-1]:
                                    y0=re[0] if v<0 else re[-1]
                                    b.scatter(x0,y0,marker='v' if v<0 else '^',s=13,c=color,clip_on=False)
                                    if abs(v)==extreme:b.annotate(f'{v:+.1f}',(x0,y0),xytext=(0,4 if v<0 else -7),textcoords='offset points',ha='center',fontsize=5.5)
                        arrays[ch+'_'+col+'_trend']=tr
                    a.set(xlim=(xe[0],xe[-1]),ylim=(ye[0],ye[-1]),title=TITLES[j]);b.set(ylim=(re[0],re[-1]),xlabel=r'$\log_{10}(d_{\rm ref}/{\rm kpc})$')
                    a.tick_params(labelbottom=False);a.yaxis.set_major_locator(MaxNLocator(5));b.yaxis.set_major_locator(MaxNLocator(3))
                    if j==0:a.set_ylabel(r'$\log_{10}(d/{\rm kpc})$');b.set_ylabel(r'$\Delta\mu$ (mag)')
                    note(a,f'N = {len(d):,}');art.letter(a,'abc'[j])
                    for n,val in dict(x=xe,y=ye,residual=re,density=h,residual_density=g).items():arrays[ch+'_'+n]=val
                art.bar(fig,im,165.2,15,58,'Weighted count per bin','max')
                legend(fig,meth)
                fig.text(.5,.89,('Stars measured by every method  ·  ' if name=='all_common' else '')+('Central distance range' if scale=='central' else 'Full distance range'),ha='center',fontsize=7.5)
                output(fig,pdf,f'field_{scale}_{k+1:02}_{name}',arrays)
        from coverage_plates import draw
        draw('field',pdf,TAB,PAGES,GRID)
    pd.DataFrame(audit).to_csv(TAB/'field_plot_domains.csv',index=False)
def cluster_data():
    p=table('cluster_roster.csv.gz').set_index('ls_id');assert p.index.is_unique
    arms={n:table(f'cluster_{n}_plot.csv.gz').set_index('ls_id') for n in METHODS+['K']}
    all_ids=set.intersection(*[set(x.index) for x in arms.values()])
    datasets={};ranges={}
    for n in METHODS+['K','all_common']:
        method='CM' if n=='all_common' else n
        ix=arms[C].index.intersection(arms[method].index)
        if n=='all_common':ix=ix[ix.isin(all_ids)]
        x=p.loc[ix].copy();x['diff']=arms[method].loc[ix,'mu50']-x.mu;x['base']=arms[C].loc[ix,'mu50']-x.mu
        datasets[n]=x
    for name in SYSTEMS:
        series=pd.concat([v[v.system==name] for v in datasets.values()])
        ranges[name]=[limits(series.gr,.05),limits(series.Mr,.25),limits(series.common_observed_r,.25),limits(np.r_[series['diff'],series.base],.5)]
    return datasets,ranges
def cluster_curve(d):
    out=[]
    for n,group in d.groupby(np.floor(d.common_observed_r*4).astype(int)):
        if len(group)<20:continue
        v=group['diff'].to_numpy();base=group.base.to_numpy()
        rng=np.random.default_rng(20261129+int(n));qt=np.quantile(v,[.16,.5,.84])
        b=np.median(rng.choice(v,(384,len(v)),replace=True),axis=1)
        out.append([(n+.5)/4,*qt,*np.quantile(b,[.025,.975]),len(v),np.median(base)])
    return np.array(out).reshape(-1,8)
def cluster_atlas():
    ds,ranges=cluster_data();names=list(ds);summaries=[];inputs={};maps=[]
    for name,d in ds.items():
        for system in SYSTEMS:
            s=d[d.system==system];tr=cluster_curve(s)
            inputs[name,system]=tr
            for scope in ['central','full']:
                rr=ranges[system][2];vr=(-3.5,2.5) if scope=='central' else ranges[system][3]
                re,ve=bins(*rr,.08),bins(*vr,.1);h=art.hist(s.common_observed_r,s['diff'],re,ve)
                if scope=='central':maps.append(h)
                inputs[name,system,scope]=(re,ve,h)
                summaries.append(dict(method=name,system=system,view=scope,n=len(s),id_hash=ident(s.index),
                      below_range=(s['diff']<vr[0]).sum(),above_range=(s['diff']>vr[1]).sum(),below_colour=(s['diff']< -1.5).sum(),above_colour=(s['diff']>1.5).sum()))
    central_cmd={'NGC_6362':((.10,.75),(0,6.8)), 'M13':((-.4,.70),(1.6,7.2)), 'M92':((.05,.60),(1,6.7))}
    def padded_limits(values):
        lo,hi=np.quantile(values,[.005,.995])
        return lo-.05*(hi-lo),hi+.05*(hi-lo)
    m30=ds[C][ds[C].system=='M30']
    central_cmd['M30']=(padded_limits(m30.gr),padded_limits(m30.Mr))
    norm=art.logc(maps);colour=TwoSlopeNorm(0,-1.5,1.5)
    with PdfPages(FIG/'Cluster_sequence_comparison_atlas.pdf') as pdf:
        for scope in ['central','full']:
            for k,name in enumerate(names):
                method='CM' if name=='all_common' else name
                fig=art.figure(101);d=ds[name];data={}
                for j,system in enumerate(SYSTEMS):
                    s=d[d.system==system];cl,ml,r,_=ranges[system];re,ve,h=inputs[name,system,scope]
                    if scope=='central':cl,ml=central_cmd[system]
                    summary=next(row for row in summaries if (row['method'],row['system'],row['view'])==(name,system,scope))
                    summary.update(cmd_outside=int((~(s.gr.between(*cl)&s.Mr.between(*ml))).sum()),gr_min=cl[0],gr_max=cl[1],Mr_min=ml[0],Mr_max=ml[1])
                    tr=inputs[name,system];l=13+39*j
                    a=art.ax_mm(fig,l,50,33,33);b=art.ax_mm(fig,l,15,33,22)
                    vals=s['diff'].to_numpy();art.density(b,re,ve,h,norm);a.scatter(s.gr,s.Mr,c=vals,s=1.35,norm=colour,cmap='RdBu_r',rasterized=True,lw=0)
                    for sign,marker in [(-1,'v'),(1,'^')]:
                        f=(sign*vals)>1.5
                        a.scatter(s.gr[f],s.Mr[f],c=vals[f],s=2.8,marker=marker,norm=colour,cmap='RdBu_r',rasterized=True,lw=0)
                    faint=s.common_observed_r>=20
                    enclosed,contour=art.contour_mass(a,s.gr[faint].to_numpy(),s.Mr[faint].to_numpy(),.025,.12)
                    sigma=s.scale_common_sigma.iloc[0];b.axhspan(-sigma,sigma,color='grey',alpha=.32,lw=0);art.line(b);art.line(b,20,True)
                    if len(tr):
                        positions=np.rint(4*(tr[:,0]-tr[0,0])).astype(int)
                        padded=np.full((positions[-1]+1,8),np.nan)
                        padded[positions]=tr
                        tr=padded
                        x=tr[:,0];b.fill_between(x,tr[:,1],tr[:,3],color=art.ORANGE,alpha=.23,lw=0)
                        b.plot(x,tr[:,7],'--',color=art.BLUE,lw=.8)
                        b.errorbar(x,tr[:,2],yerr=np.maximum(0,[tr[:,2]-tr[:,4],tr[:,5]-tr[:,2]]),fmt='.-',color=art.RED,ms=2,lw=.8,capsize=1.2)
                        far=(tr[:,2]<ve[0])|(tr[:,2]>ve[-1])
                        if far.any():
                            extreme=tr[np.nanargmax(np.abs(tr[:,2]))]
                            b.annotate(f'{extreme[2]:+.1f}',(extreme[0],ve[0] if extreme[2]<0 else ve[-1]),xytext=(0,6 if extreme[2]<0 else -9),textcoords='offset points',ha='center',fontsize=6,color=art.RED)
                    a.set(title=system.replace('_',' '),xlim=cl,ylim=ml[::-1],xlabel=r'$(g-r)_0$');b.set(xlim=r,ylim=(ve[0],ve[-1]),xlabel='Observed $r$')
                    for ax in [a,b]:ax.xaxis.set_major_locator(MaxNLocator(4));ax.yaxis.set_major_locator(MaxNLocator(4))
                    if j==0:a.set_ylabel(r'$M_{r,\rm ref}$ (mag)');b.set_ylabel(r'$\Delta\mu$ (mag)')
                    note(a,f'N = {len(s):,}');art.letter(a,'abcd'[j])
                    for key,val in dict(r=re,residual=ve,density=h,trend=tr,contour=contour).items():data[system+'_'+key]=val
                art.bar(fig,plt.cm.ScalarMappable(colour,'RdBu_r'),165,50,33,r'$\Delta\mu$ (mag)','both')
                art.bar(fig,plt.cm.ScalarMappable(norm,'viridis'),165,15,22,'Count','max')
                legend(fig,method);fig.text(.5,.878,('Stars measured by every method  ·  ' if name=='all_common' else '')+('Central residuals' if scope=='central' else 'Full residual sequences'),ha='center',fontsize=7.5)
                output(fig,pdf,f'cluster_{scope}_{k+1:02}_{name}',data)
        from coverage_plates import draw
        draw('cluster',pdf,TAB,PAGES,GRID)
    pd.DataFrame(summaries).to_csv(TAB/'cluster_plot_domains.csv',index=False)
if __name__=='__main__':
    PAGES.mkdir(exist_ok=True,parents=True);GRID.mkdir(exist_ok=True,parents=True)
    for family in sys.argv[1:] or ['field','cluster']:
        (field_atlas if family=='field' else cluster_atlas)()
