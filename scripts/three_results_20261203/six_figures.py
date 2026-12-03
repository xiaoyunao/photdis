"""Render the original two scientific layouts once per distance method."""
from pathlib import Path
import json
import sys

import matplotlib
matplotlib.use('Agg')
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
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
FIELD_LIMITS={'gaia':(-1.6,.6),'specdis':(-1.1,2.1),'spdist':(-1.1,2.1)}
FIELD_RESIDUAL=(-5.,2.)
CMD_COLOUR=(-.2,.9)
CMD_MAG={'NGC_6362':(.25,6.75),'M13':(.75,7.25),'M92':(.5,7.)}
CMD_RESIDUAL_COLOURS=(-2.,2.)


def window_edges(limits,width):
    return np.linspace(*limits,int(np.ceil((limits[1]-limits[0])/width))+1)


def inside(values,limits):
    return (values>=limits[0])&(values<=limits[1])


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
        limits=FIELD_LIMITS[k]
        xy=window_edges(limits,.035)
        re=window_edges(FIELD_RESIDUAL,.10)
        styles[k]=(xy,re)
        for m in METHODS:
            y=(p[m]-10)/5.
            diff=p[m]-ref
            ok=eligible&np.isfinite(y)
            in_x=ok&inside(x,limits)
            in_top=in_x&inside(y,limits)
            in_residual=in_x&inside(diff,FIELD_RESIDUAL)
            h=art.hist(x[ok],y[ok],xy,xy,p['weight'][ok])
            g=art.hist(x[ok],diff[ok],xy,re,p['weight'][ok])
            np.testing.assert_allclose([h.sum(),g.sum()],
                                       [p['weight'][in_top].sum(),p['weight'][in_residual].sum()],rtol=1e-12)
            maps[m,k]=(h,g,int(eligible.sum()),int(ok.sum()))
            over.append(dict(method=m,reference=k,parent=int(eligible.sum()),supported=int(ok.sum()),
                             xlim=list(limits),ylim=list(limits),residual=list(FIELD_RESIDUAL),
                             upper_visible=int(in_top.sum()),residual_visible=int(in_residual.sum()),
                             residual_below=int((in_x&(diff<FIELD_RESIDUAL[0])).sum()),
                             residual_above=int((in_x&(diff>FIELD_RESIDUAL[1])).sum())))
    norm=art.logc([x for h,g,*_ in maps.values() for x in (h,g)])
    for method in METHODS:
        fig=art.figure(97)
        for j,(key,title) in enumerate(CHANNELS.items()):
            xy,re=styles[key]
            h,g,parent,n=maps[method,key]
            left=[15,67,119][j]
            a=art.ax_mm(fig,left,29,45,45)
            b=art.ax_mm(fig,left,14,45,14,sharex=a)
            im=art.density(a,xy,xy,h,norm)
            art.density(b,xy,re,g,norm)
            limits=FIELD_LIMITS[key]
            a.plot(limits,limits,'--',color=art.GREY,lw=.7)
            art.line(b)
            a.set(xlim=limits,ylim=limits,aspect='equal')
            b.set(ylim=FIELD_RESIDUAL,xlabel=r'$\log_{10}(d_{\rm ref}/{\rm kpc})$')
            ticks=[-1.5,-1.,-.5,0.,.5] if key=='gaia' else [-1.,0.,1.,2.]
            a.set_yticks(ticks)
            b.set_xticks(ticks)
            b.set_yticks([-5,-2,0,2])
            a.tick_params(labelbottom=False)
            if j==0:
                a.set_ylabel(r'$\log_{10}(d_{50}/{\rm kpc})$')
                b.set_ylabel(r'$\Delta\mu$ (mag)')
            art.letter(a,'abc'[j])
            a.text(.5,1.065,title,ha='center',va='bottom',transform=a.transAxes,fontsize=9)
            a.text(.5,1.01,f'{n:,} / {parent:,}',ha='center',va='bottom',transform=a.transAxes,fontsize=7)
        bar=art.bar(fig,im,166,14,60,'Weighted stars per bin')
        bar.ax.minorticks_off()
        finish(fig,'02',method,len(p['ls_id']))
    return over


def clusters():
    p=read('cluster_figure_inputs')
    maps={};style={};over=[]
    x=p['common_observed_r'];delta={m:p[m]-p['mu'] for m in METHODS}
    cnorm=Normalize(*CMD_RESIDUAL_COLOURS,clip=True)
    for name in CLUSTERS:
        sel=p['system']==name
        re=edges([x[sel]],.08)
        de=edges([delta[m][sel] for m in METHODS],.10)
        style[name]=(re,de)
        visible_cmd=sel&inside(p['gr'],CMD_COLOUR)&inside(p['Mr'],CMD_MAG[name])
        for m in METHODS:
            ok=sel&np.isfinite(delta[m])
            h=art.hist(x[ok],delta[m][ok],re,de)
            assert h.sum()==ok.sum()
            maps[m,name]=h
            over.append(dict(method=m,system=name,parent=int(sel.sum()),supported=int(ok.sum()),
                             xlim=list(CMD_COLOUR),ylim=list(CMD_MAG[name]),cmd_visible=int(visible_cmd.sum()),
                             cmd_predictions_visible=int((visible_cmd&ok).sum()),
                             residual=[de[0],de[-1]],colour_range=list(CMD_RESIDUAL_COLOURS)))
    norm=art.logc(list(maps.values()))
    for method in METHODS:
        fig=art.figure(111)
        for j,name in enumerate(CLUSTERS):
            sel=p['system']==name
            ok=sel&np.isfinite(delta[method])
            missing=sel&~ok
            re,de=style[name]
            h=maps[method,name]
            left=[15,67,119][j]
            a=art.ax_mm(fig,left,54,45,40)
            b=art.ax_mm(fig,left,15,45,26)
            a.scatter(p['gr'][missing],p['Mr'][missing],s=1.5,c='#c7c9ca',lw=0,rasterized=True)
            a.scatter(p['gr'][ok],p['Mr'][ok],s=2,c=delta[method][ok],norm=cnorm,cmap='RdBu_r',lw=0,rasterized=True)
            art.letter(a,'abc'[j])
            a.set(title=name.replace('_',' '),xlim=CMD_COLOUR,ylim=CMD_MAG[name][::-1],xlabel=r'$(g-r)_0$')
            im=art.density(b,re,de,h,norm)
            sigma=p['scale_common_sigma'][sel][0]
            b.axhspan(-sigma,sigma,color='grey',alpha=.27,lw=0)
            art.line(b)
            art.line(b,20,True)
            b.set(xlim=(re[0],re[-1]),ylim=(de[0],de[-1]),xlabel='Observed $r$ (mag)')
            b.text(.04,1.025,f'{ok.sum():,} / {sel.sum():,} with distances',ha='left',va='bottom',
                   transform=b.transAxes,fontsize=7)
            for ax in (a,b):
                ax.xaxis.set_major_locator(MaxNLocator(4))
                ax.yaxis.set_major_locator(MaxNLocator(5))
            if j==0:
                a.set_ylabel(r'$M_{r,\rm ref}$ (mag)')
                b.set_ylabel(r'$\Delta\mu$ (mag)')
        cb=art.bar(fig,plt.cm.ScalarMappable(cnorm,'RdBu_r'),166,54,40,r'$\Delta\mu$ (mag)')
        cb.set_ticks([-2,-1,0,1,2])
        bar=art.bar(fig,im,166,15,26,'Members per bin')
        bar.ax.minorticks_off()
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
