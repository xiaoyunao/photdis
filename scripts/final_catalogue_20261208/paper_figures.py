"""Render only the figures slated for the final manuscript."""
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from matplotlib import pyplot as plt, ticker
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import numpy as np

import photdis_final_v2_figures as art


def load(path):
    return json.loads(path.read_text())


def information(sky,inputs,out):
    t=art.read(inputs/'information_reference_training.npz')
    grid=sky['plot_grid'].sum(0)
    parent=grid.sum(2)
    good=grid[:,:,1]+grid[:,:,3]
    prob=np.divide(good,parent,out=np.full(parent.shape,np.nan),where=parent>0)
    rx,cx=sky['plot_r'],sky['plot_gr']
    ab=np.linspace(-7,19,79)
    fig=art.figure(116)
    meta=[]
    panels=(
        (parent,parent,rx,cx,'Observed PSF sources','Sources per cell'),
        (prob,good,rx,cx,'Distance PDF support','Fraction with a PDF'),
        (t['ref_weight'],t['ref_count'],rx,cx,'Distance reference population','Reference weight per cell'),
        (t['A_grz_weight'],t['A_grz_count'],cx,ab,'Training luminosity distribution','Training weight per cell'),
    )
    for i,(value,n,x,y,title,legend) in enumerate(panels):
        left=[14,101][i%2]
        bottom=[68,13][i//2]
        ax=art.ax_mm(fig,left,bottom,62,39)
        norm=Normalize(0,1) if i==1 else art.logc([value])
        im=art.density(ax,x,y,value,norm,positive=i!=1)
        art.bar(fig,im,left+63.2,bottom,39,legend,'neither' if i==1 else 'max')
        xl,yl=([14,23],[-.4,2.1]) if i<3 else ([-.4,2.1],[17,-4])
        ax.set(title=title,xlim=xl,ylim=yl,xlabel='Observed $r$ (mag)' if i<3 else '$(g-r)_0$ (mag)',
               ylabel='$(g-r)_0$ (mag)' if i<3 else '$M_g$ (mag)')
        if i<3:
            for magnitude in (20,21,22):
                art.line(ax,magnitude,True,color='#e7e7e7',zorder=5)
            ax.set_xticks([14,16,18,20,21,22,23])
        art.letter(ax,chr(97+i))
        counts=(sky['states'].sum(),sky['states'][:,[1,3]].sum(),t['reference_n'],t['A_grz_total_n'])
        inside=((x[:-1]>=min(xl)-1e-9)&(x[1:]<=max(xl)+1e-9))[:,None]&(
                 (y[:-1]>=min(yl)-1e-9)&(y[1:]<=max(yl)+1e-9))[None,:]
        meta.append(dict(panel=title,n_full=int(counts[i]),n_in_display_grid=int(n[inside].sum()),
                         n_outside_display_grid=int(counts[i]-n[inside].sum()),
                         n_in_saved_grid=int(n.sum()),**art.sat(value,norm)))
    art.save(fig,out,'Fig01_information_domain',dict(t,r_edges=rx,colour_edges=cx,abs_edges=ab,
             observed=parent,supported=good,support_fraction=prob,route_grid=grid),meta)


def hsc(inputs,out,old):
    fields=('ELAIS-N1','E-COSMOS')
    phases=(('Stellar label',1,art.BLUE,'-'),('Compact, other template',2,art.ORANGE,'-'),
            ('Extended',3,art.TEAL,'-'),('Unknown',0,art.GREY,'--'))
    r_edges=old['r_edges']
    res_edges=old['photo_residual_edges']
    xx,yy=old['colour_limits']
    fig=art.figure(101)
    meta=[]
    data={}
    norm=art.logc([old[f'{f}_photo'] for f in fields])
    for i,name in enumerate(fields):
        t=art.read(inputs/f'{name}_photometry.npz')
        r,v=t['r'],t['sigma_residual']
        colour=t['colour']
        left=[16,97][i]
        a=art.ax_mm(fig,left,71,67,18)
        b=art.ax_mm(fig,left,14,67,36)
        im=art.density(a,r_edges,res_edges,old[f'{name}_photo'],norm)
        a.axhspan(-1,1,color='#adadad',alpha=.24,lw=0)
        art.line(a)
        tr=old[f'{name}_photo_trend']
        a.plot(tr[:,0],tr[:,2],c=art.RED,lw=1.1)
        a.set(title=name,xlim=(18.5,23),ylim=(-4.5,4.5),yticks=(-4,0,4),
              xlabel='Observed $r$ (mag)')
        b.set(xlim=xx,ylim=yy,xlabel=r'$(g_{\rm HSC}-i_{\rm HSC})_{\rm obs}$ (mag)')
        if i==0:
            a.set_ylabel(r'$g$ residual / $\sigma$')
            b.set_ylabel(r'$(u_{\rm CLAUDS}-g_{\rm HSC})_{\rm obs}$ (mag)')
        art.letter(a,'ab'[i])
        art.letter(b,'cd'[i])
        meta.append(dict(**art.audit(name+' photometry',r,v,[18.5,23],[-4.5,4.5]),**art.sat(old[f'{name}_photo'],norm)))
        for label,k,c,ls in phases:
            sel=(r>=20)&(r<23)&(t['morphology_class']==k)&np.isfinite(colour).all(axis=1)
            cc=colour[sel]
            frac,histogram=art.contour_mass(b,*cc.T,.04,.05,color=c,ls=ls)
            meta.append(dict(**art.audit(name+' '+label,*cc.T,xx,yy),contour_mass=frac,
                             total_category=int(((r>=20)&(r<23)&(t['morphology_class']==k)).sum())))
            data[f'{name}_population_{k}']=histogram
        data.update({f'{name}_photo':old[f'{name}_photo'],f'{name}_trend':tr,
                     **{f'{name}_{k}':a for k,a in t.items()}})
    cb=art.bar(fig,im,165.2,71,18,'Pairs per bin','max')
    cb.set_ticks([v for v in (1,3,10,30,100) if v<=norm.vmax])
    cb.ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%d'))
    cb.ax.yaxis.set_minor_formatter(ticker.NullFormatter())
    handles=[Line2D([],[],color=c,ls=ls) for _,_,c,ls in phases]
    fig.legend(handles,[x[0] for x in phases],loc='center',bbox_to_anchor=(.49,.554),
               frameon=False,ncol=4,columnspacing=.9)
    art.save(fig,out,'HSC_independent_photometry',dict(data,r_edges=r_edges,residual_edges=res_edges,
              colour_limits=np.array([xx,yy])),meta)


def copies(repo,out):
    paths=repo/'figures'
    hints={
        'A_Fig02_colour_distances':'three_results_20261203',
        'A_Fig04_colour_clusters':'three_results_20261203',
        'Final_A_distance_selection':'science_closeout_20261208',
        'P1_physical_distance_validation':'science_closeout_20261208',
    }
    for name,parent in hints.items():
        for ext in ('pdf','png'):
            src=paths/parent/f'{name}.{ext}'
            shutil.copyfile(src,out/src.name)
    old=repo/'manifests'
    for folder,names in {
        'three_results_20261203':('field_figure_inputs.npz','cluster_figure_inputs.npz','figure_ranges.json'),
        'science_closeout_20261208':('physical_paired.csv','distance_selection_matrices.npz','distance_selection_response.csv',
                                   'prior_strata.csv','prior_overall_and_faint.csv','external_validation.csv',
                                   'application_coverage.csv','north_south_seam.csv','prior_source_response.csv.gz',
                                   'prior_scenarios.csv','gd1_appendix_windows.csv'),
        'physical_priors_20261202':('heldout_bands.csv.gz','heldout_paired.csv'),
    }.items():
        for name in names:
            shutil.copyfile(old/folder/name,out.parent/'tables'/name)


def render(root,repo,inputs,preview=False):
    destination=root/('paper_review' if preview else 'paper_package')
    out=destination/'figures'
    tables=destination/'tables'
    out.mkdir(exist_ok=True,parents=True)
    tables.mkdir(exist_ok=True,parents=True)
    historical=repo/'figures/photdis_final_v2'
    prior_module=repo/'scripts/science_closeout_20261208/figures.py'
    spec=spec_from_file_location('closeout_figures',prior_module)
    prior=module_from_spec(spec)
    spec.loader.exec_module(prior)
    copies(repo,out)
    prior.DATA=repo/'manifests/science_closeout_20261208'
    prior.OUT=out
    prior.sensitivity(inputs/'prior_examples.npz')
    for name in ('prior_examples.npz','prior_examples.csv','prior_example_sources.json','prior_branch_changes.csv',
                 'information_sources.json','hsc_sources.json'):
        shutil.copyfile(inputs/name,tables/name)
    hsc(inputs,out,art.read(historical/'Fig06_deep_field_constraints.npz'))
    with TemporaryDirectory(prefix='plates-',dir=destination) as tmp:
        inputs_temp=Path(tmp)
        (inputs_temp/'seam').mkdir()
        (inputs_temp/'figures').mkdir()
        old=art.read(inputs/'seam_photometry_archive.npz')
        final=art.read(inputs/'final_seam_pairs.npz')
        keys=('phot_r','phot_colour','phot_delta')
        np.savez(inputs_temp/'seam/seam_figure_inputs.npz',**{k:old[k] for k in keys},
                 **{k:final[k] for k in ('r','delta','block')})
        art.seam(inputs_temp,None,out)
        shutil.copyfile(inputs/'final_seam_pairs.npz',tables/'final_seam_pairs.npz')
        if not preview:
            receipt=load(root/'reports/complete.json')
            sky=art.read(root/'reports/catalogue_sky.npz')
            assert int(sky['nside'])==64 and sky['sky_order']=='NESTED' and sky['sky_frame']=='ICRS'
            footprint=art.read(historical/'FigA1_sky_footprint.npz')
            parent=sky['states'].sum((0,1))
            np.testing.assert_array_equal(footprint['counts'][0],parent)
            pdf=sky['layer_pdf_mass'].sum(0)
            footprint['counts']=np.array([parent,pdf[:3].sum(0),pdf[3],pdf[4]])
            np.savez(inputs_temp/'figures/FigA1_sky_footprint.npz',**footprint)
            art.sky(inputs_temp,None,out)
            information(sky,inputs,out)
            for name in ('complete.json','magnitude_counts.csv','distance_layers.csv','field_dictionary.json'):
                shutil.copyfile(root/'reports'/name,tables/name)
    return destination


if __name__=='__main__':
    root,repo,inputs=map(Path,sys.argv[1:4])
    preview=len(sys.argv)>4 and sys.argv[4]=='preview'
    render(root,repo,inputs,preview)
