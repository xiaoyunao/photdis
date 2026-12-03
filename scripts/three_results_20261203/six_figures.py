"""Render the original two scientific layouts once per distance method."""
from pathlib import Path
import json
import sys

import matplotlib
matplotlib.use('Agg')
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import MaxNLocator

import photdis_final_v2_figures as art

ROOT=Path(__file__).resolve().parents[2]
TAB=ROOT/'manifests/three_results_20261203'
FIG=ROOT/'figures/three_results_20261203'
METHODS={
    'A':('colour','Colour-based distances',
         'Gaia and spectroscopic distances calibrate absolute magnitude from colours.'),
    'B':('physical','Physical posterior distances',
         'Stellar-model fluxes with age, metallicity, mass, binary and Galactic population priors.'),
    'C':('gaia_magnitude','Gaia-trained colours + apparent magnitude',
         'Gaia parallaxes alone calibrate absolute magnitude from colours and apparent g.')
}
CHANNELS={'gaia':'Gaia geometry','specdis':'SpecDis','spdist':'SPDist'}
CLUSTERS=('NGC_6362','M13','M92')


def edges(values,width):
    finite=np.concatenate([np.ravel(x)[np.isfinite(x).ravel()] for x in values])
    lo,hi=np.floor((finite.min()-width*.5)/width),np.ceil((finite.max()+width*.5)/width)
    return np.arange(lo,hi+1)*width


def read(name):
    return art.read(TAB/(name+'.npz'))


def finish(fig,kind,method,n):
    field=kind=='02'
    tag,title,desc=METHODS[method]
    fig.text(.5,.979,title,fontsize=11.5,ha='center',va='top')
    fig.text(.5,.93,desc,fontsize=8,ha='center',va='top')
    if field:
        fig.text(.5,.888,f'Field sample: {n:,} stars',fontsize=7.5,ha='center',va='top')
    stem=f'{method}_Fig{kind}_{tag}_{"distances" if field else "clusters"}'
    fig.savefig(FIG/(stem+'.pdf'),dpi=450)
    fig.savefig(FIG/(stem+'.png'),dpi=300)
    plt.close(fig)


def field():
    p=read('field_figure_inputs')
    maps={}
    styles={}
    over=[]
    for k in CHANNELS:
        ref=p[k]
        x=(ref-10)/5.
        eligible=np.isfinite(x)
        xe=edges([x[eligible]],.035)
        ye=edges([(p[m][eligible]-10)/5 for m in METHODS],.035)
        re=edges([p[m][eligible]-ref[eligible] for m in METHODS],.10)
        styles[k]=(xe,ye,re)
        for m in METHODS:
            y=(p[m]-10)/5.
            diff=p[m]-ref
            ok=eligible&np.isfinite(y)
            h=art.hist(x[ok],y[ok],xe,ye,p['weight'][ok])
            g=art.hist(x[ok],diff[ok],xe,re,p['weight'][ok])
            np.testing.assert_allclose([h.sum(),g.sum()],p['weight'][ok].sum(),rtol=1e-12)
            tr=art.profile(x[ok],diff[ok],edges([x[eligible]],.25),p['weight'][ok],24,20,p['block'][ok])
            maps[m,k]=(h,g,tr,int(eligible.sum()),int(ok.sum()))
            over.append(dict(method=m,reference=k,parent=int(eligible.sum()),supported=int(ok.sum()),
                             xlim=[xe[0],xe[-1]],ylim=[ye[0],ye[-1]],residual=[re[0],re[-1]]))
    norm=art.logc([x for h,g,*_ in maps.values() for x in (h,g)])
    for method in METHODS:
        fig=art.figure(105)
        for j,(key,title) in enumerate(CHANNELS.items()):
            xe,ye,re=styles[key]
            h,g,tr,parent,n=maps[method,key]
            left=[15,67,119][j]
            a=art.ax_mm(fig,left,32,45,49)
            b=art.ax_mm(fig,left,14,45,17,sharex=a)
            im=art.density(a,xe,ye,h,norm)
            art.density(b,xe,re,g,norm)
            a.plot([xe[0],xe[-1]],[xe[0],xe[-1]],'--',color=art.GREY,lw=.7)
            art.line(b)
            if len(tr):
                # A gap is visible whenever a distance bin fails its sample-size requirement.
                bins=edges([p[key][np.isfinite(p[key])]/5.-2],.25)
                ix=np.searchsorted(bins,tr[:,0],side='right')-1
                result=np.full((len(bins)-1,tr.shape[1]),np.nan)
                result[ix]=tr
                x,q=result[:,0],result[:,2]
                b.plot(x,q,marker='.',ms=2.8,lw=1.05,c=art.RED)
                b.fill_between(x,result[:,6],result[:,7],color=art.RED,alpha=.27,lw=0)
            a.set(xlim=(xe[0],xe[-1]),ylim=(ye[0],ye[-1]),title=title)
            b.set(ylim=(re[0],re[-1]),xlabel=r'$\log_{10}(d_{\rm ref}/{\rm kpc})$')
            a.tick_params(labelbottom=False)
            a.yaxis.set_major_locator(MaxNLocator(5))
            b.yaxis.set_major_locator(MaxNLocator(4))
            if j==0:
                a.set_ylabel(r'$\log_{10}(d_{50}/{\rm kpc})$')
                b.set_ylabel(r'$\Delta\mu$ (mag)')
            art.letter(a,'abc'[j])
            a.text(.96,.045,f'{n:,} / {parent:,}',ha='right',va='bottom',transform=a.transAxes,fontsize=7,
                   bbox=dict(facecolor='white',edgecolor='none',pad=1,alpha=.9))
        art.bar(fig,im,166,14,67,'Weighted stars per bin')
        finish(fig,'02',method,len(p['ls_id']))
    return over


def cluster_profile(x,y,grid):
    out=np.full((len(grid)-1,5),np.nan)
    for i,(lo,hi) in enumerate(zip(grid[:-1],grid[1:])):
        d=y[(x>=lo)&(x<hi)]
        if len(d)<20:
            continue
        rng=np.random.default_rng(20261203+i)
        boot=np.median(rng.choice(d,(384,len(d)),replace=True),axis=1)
        out[i]=[*np.quantile(d,[.16,.5,.84]),*np.quantile(boot,[.025,.975])]
    return out


def clusters():
    p=read('cluster_figure_inputs')
    maps={};style={};over=[]
    x=p['common_observed_r'];delta={m:p[m]-p['mu'] for m in METHODS}
    range_colour=edges([delta[m][np.isin(p['system'],CLUSTERS)] for m in METHODS],.5)
    cnorm=TwoSlopeNorm(vmin=range_colour[0],vcenter=0,vmax=range_colour[-1])
    for name in CLUSTERS:
        sel=p['system']==name
        gr,Mr=p['gr'][sel],p['Mr'][sel]
        re=edges([x[sel]],.08)
        de=edges([delta[m][sel] for m in METHODS],.10)
        grid=edges([x[sel]],.25)
        style[name]=(edges([gr],.05),edges([Mr],.2),re,de,grid)
        for m in METHODS:
            ok=sel&np.isfinite(delta[m])
            h=art.hist(x[ok],delta[m][ok],re,de)
            assert h.sum()==ok.sum()
            maps[m,name]=h,cluster_profile(x[ok],delta[m][ok],grid)
            over.append(dict(method=m,system=name,parent=int(sel.sum()),supported=int(ok.sum()),
                             residual=[de[0],de[-1]],colour_range=[range_colour[0],range_colour[-1]]))
    norm=art.logc([h for h,_ in maps.values()])
    for method in METHODS:
        fig=art.figure(111)
        for j,name in enumerate(CLUSTERS):
            sel=p['system']==name
            ok=sel&np.isfinite(delta[method])
            missing=sel&~ok
            cl,ml,re,de,grid=style[name]
            h,tr=maps[method,name]
            left=[15,67,119][j]
            a=art.ax_mm(fig,left,54,45,40)
            b=art.ax_mm(fig,left,15,45,26)
            a.scatter(p['gr'][missing],p['Mr'][missing],s=1.5,c='#c7c9ca',lw=0,rasterized=True)
            a.scatter(p['gr'][ok],p['Mr'][ok],s=2,c=delta[method][ok],norm=cnorm,cmap='RdBu_r',lw=0,rasterized=True)
            faint=sel&(x>=20)
            art.contour_mass(a,p['gr'][faint],p['Mr'][faint],.025,.12)
            art.letter(a,'abc'[j])
            a.set(title=name.replace('_',' '),xlim=(cl[0],cl[-1]),ylim=(ml[-1],ml[0]),xlabel=r'$(g-r)_0$')
            im=art.density(b,re,de,h,norm)
            sigma=p['scale_common_sigma'][sel][0]
            b.axhspan(-sigma,sigma,color='grey',alpha=.27,lw=0)
            art.line(b)
            art.line(b,20,True)
            cx=(grid[:-1]+grid[1:])/2
            b.fill_between(cx,tr[:,0],tr[:,2],color=art.ORANGE,alpha=.27,lw=0)
            b.fill_between(cx,tr[:,3],tr[:,4],color=art.RED,alpha=.33,lw=0)
            b.plot(cx,tr[:,1],'.-',color=art.RED,lw=.9,ms=2.7)
            b.set(xlim=(re[0],re[-1]),ylim=(de[0],de[-1]),xlabel='Observed $r$ (mag)')
            b.text(.04,1.025,f'{ok.sum():,} / {sel.sum():,} with distances',ha='left',va='bottom',
                   transform=b.transAxes,fontsize=7)
            for ax in (a,b):
                ax.xaxis.set_major_locator(MaxNLocator(4))
                ax.yaxis.set_major_locator(MaxNLocator(5))
            if j==0:
                a.set_ylabel(r'$M_{r,\rm ref}$ (mag)')
                b.set_ylabel(r'$\Delta\mu$ (mag)')
        art.bar(fig,plt.cm.ScalarMappable(cnorm,'RdBu_r'),166,54,40,r'$\Delta\mu$ (mag)')
        art.bar(fig,im,166,15,26,'Members per bin')
        finish(fig,'04',method,len(p['ls_id']))
    return over


if __name__=='__main__':
    FIG.mkdir(exist_ok=True,parents=True)
    output=TAB/'figure_ranges.json'
    parts=sys.argv[1:]
    if not parts:
        result=field()+clusters()
    else:
        if len(parts)!=1 or parts[0] not in ('field','clusters'):
            raise ValueError(parts)
        stage=parts[0]
        fresh=field() if stage=='field' else clusters()
        kind='reference' if stage=='field' else 'system'
        existing=json.loads(output.read_text()) if output.exists() else []
        result=[x for x in existing if kind not in x]+fresh
    output.write_text(json.dumps(result,indent=2)+'\n')
